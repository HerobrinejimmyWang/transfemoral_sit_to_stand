"""Fetch selected TF03 archive members using HTTP ranges, without the large raw exports."""
from pathlib import Path
import io, json, zipfile, requests, hashlib

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / 'sources'
SOURCES.mkdir(parents=True, exist_ok=True)
metadata_path = SOURCES / 'figshare_metadata.json'
if not metadata_path.exists():
    response = requests.get('https://api.figshare.com/v2/articles/26282872', timeout=60)
    response.raise_for_status()
    metadata_path.write_text(json.dumps(response.json(), indent=2), encoding='utf-8')
meta = json.loads(metadata_path.read_text(encoding='utf-8'))
info = next(f for f in meta['files'] if f['name'] == 'TF03_MATLAB.zip')

class RemoteArchive(io.RawIOBase):
    def __init__(self):
        self.pos = 0
        self.total = info['size']
        tail_path = SOURCES / 'TF03_zip_tail.bin'
        if not tail_path.exists():
            response = requests.get(info['download_url'], headers={'Range':'bytes=-65536'}, timeout=90)
            response.raise_for_status()
            assert response.status_code == 206
            tail_path.write_bytes(response.content)
        tail = tail_path.read_bytes()
        self.cache = [(self.total-len(tail),tail)]
        self.session = requests.Session()
    def seekable(self): return True
    def readable(self): return True
    def tell(self): return self.pos
    def seek(self, offset, whence=0):
        self.pos = offset if whence==0 else self.pos+offset if whence==1 else self.total+offset
        return self.pos
    def read(self, n=-1):
        if n < 0: n = self.total-self.pos
        n = min(n,self.total-self.pos)
        if not n: return b''
        for start, buf in self.cache:
            if start <= self.pos and self.pos+n <= start+len(buf):
                result=buf[self.pos-start:self.pos-start+n]
                self.pos += n
                return result
        start=self.pos
        end=min(self.total-1,start+max(n,65536)-1)
        print('HTTP range',start,end,flush=True)
        response=self.session.get(info['download_url'],headers={'Range':f'bytes={start}-{end}'},timeout=(30,120))
        response.raise_for_status()
        assert response.status_code==206, response.status_code
        assert response.headers['Content-Range'].startswith(f'bytes {start}-{end}/')
        buf=response.content
        assert len(buf)==end-start+1
        self.cache.append((start,buf))
        self.pos+=n
        return buf[:n]

manifest=[]
with zipfile.ZipFile(RemoteArchive()) as archive:
    print('\n'.join(f'{i.filename}  {i.file_size}' for i in archive.infolist()),flush=True)
    (SOURCES/'archive_listing.json').write_text(json.dumps([{'name':i.filename,'bytes':i.file_size,'compressed':i.compress_size} for i in archive.infolist()],indent=2))
    for member in archive.infolist():
        name=member.filename
        if not (name.endswith('_intact_seg_zoom00.mat') or name.endswith('_intact_seg_zoom30.mat') or name.endswith('_prosthesis_seg_zoom00.mat') or name.endswith('_subjectinfo.mat') or name.endswith('.m')):
            continue
        out=ROOT/'data'/Path(name)
        out.parent.mkdir(parents=True,exist_ok=True)
        contents=archive.read(member) # zipfile validates CRC32
        out.write_bytes(contents)
        manifest.append({'member':name,'bytes':len(contents),'sha256':hashlib.sha256(contents).hexdigest(),'crc32':f'{member.CRC:08x}'})
        print('Saved and CRC verified',name,len(contents),flush=True)
(SOURCES/'subset_manifest.json').write_text(json.dumps({'article_doi':meta['doi'],'archive':info,'members':manifest},indent=2))
paper=SOURCES/'dataset_paper.pdf'
if not paper.exists():
    response=requests.get('https://stacks.cdc.gov/view/cdc/208875/cdc_208875_DS1.pdf',timeout=90)
    response.raise_for_status()
    assert response.content.startswith(b'%PDF')
    paper.write_bytes(response.content)
