"""Descriptive TF03 pilot. No hypothesis tests or population estimates."""
from pathlib import Path
import argparse, csv, json, os
import numpy as np
from scipy.io import loadmat
os.environ.setdefault('MPLCONFIGDIR',str(Path(__file__).resolve().parents[1]/'work'/'matplotlib_cache'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

parser=argparse.ArgumentParser()
parser.add_argument('--data-dir',type=Path,default=Path(__file__).resolve().parents[1]/'data')
parser.add_argument('--output-dir',type=Path,default=Path(__file__).resolve().parents[1]/'results'/'pilot_TF03')
args=parser.parse_args()
args.output_dir.mkdir(parents=True,exist_ok=True)
primary=next(args.data_dir.rglob('TF03_STS_01_intact_seg_zoom00.mat'))
d=loadmat(primary,simplify_cells=True)['data']

def summary(a):
    a=np.asarray(a,dtype=float)
    a=a[np.isfinite(a)]
    return {'n':len(a),'mean':float(np.mean(a)) if len(a) else None,'sd':float(np.std(a,ddof=1)) if len(a)>1 else None,'min':float(np.min(a)) if len(a) else None,'max':float(np.max(a)) if len(a) else None}

results={'subject':'TF03','source_doi':'10.6084/m9.figshare.26282872.v2','source_file':primary.name,'segmentation':'intact-side, zoom00 (no padding)','normalization_note':'No mass renormalization. GRF scale is unresolved against the paper; use only dimensionless within-sample foot-force shares. Moments/powers retain author Nm/kg and W/kg labels.','metadata_discrepancy':'MAT subject_info.weight_kg is 92; paper Table 1 gives 88.64 kg. Absolute re-scaling is not attempted.','tasks':{}}
rows=[]
for task in ['up','down']:
    p=d[task]; n=p['time'].shape[1]
    hand_ids=set(np.atleast_1d(d['segmentation_info']['reps_with_nans'][task]['hands']).astype(int).tolist())
    for i in range(n):
        t=p['time'][:,i]
        assert np.all(np.diff(t)>0)
        a=p['intact_side']; b=p['prosthesis_side']
        fi=a['GRF_Z'][:,i]; fp=b['GRF_Z'][:,i]
        denominator=fi+fp
        assert np.all(denominator>0)
        share=fi/denominator
        moment=a['knee_torque_X'][:,i]; power=a['knee_power'][:,i]
        kinetic_valid=bool(np.all(np.isfinite(moment)) and np.all(np.isfinite(power)))
        assert kinetic_valid == (i+1 not in hand_ids)
        row={'task':task,'repetition':i+1,'uses_hands':i+1 in hand_ids,'duration_s':float(t[-1]-t[0]),'mean_intact_foot_force_share_pct':float(100*np.trapezoid(share,t)/(t[-1]-t[0])),'intact_knee_rom_deg':float(np.ptp(a['knee_angle_X'][:,i])),'prosthesis_knee_rom_deg':float(np.ptp(b['knee_angle_X'][:,i])),'kinetics_valid':kinetic_valid,'peak_intact_knee_extension_moment_Nm_kg':float(np.max(moment)) if kinetic_valid else None,'intact_knee_positive_work_J_kg':float(np.trapezoid(np.maximum(power,0),t)) if kinetic_valid else None,'intact_knee_negative_work_J_kg':float(np.trapezoid(np.minimum(power,0),t)) if kinetic_valid else None}
        rows.append(row)
    taskrows=[r for r in rows if r['task']==task]
    results['tasks'][task]={'repetitions':n,'hand_assisted_repetitions':sorted(hand_ids),'valid_kinetic_repetitions':sum(r['kinetics_valid'] for r in taskrows),'descriptive':{key:summary([r[key] for r in taskrows if r[key] is not None]) for key in taskrows[0] if key not in ['task','repetition','uses_hands','kinetics_valid']},'unassisted_mean_intact_foot_force_share_pct':summary([r['mean_intact_foot_force_share_pct'] for r in taskrows if not r['uses_hands']])}

# A second segmentation definition checks sensitivity without treating alternative
# representations of the same movements as additional independent repetitions.
for f in args.data_dir.rglob('TF03_STS_01_prosthesis_seg_zoom00.mat'):
    alt=loadmat(f,simplify_cells=True)['data']
    results['alternative_segmentation']={}
    for task in ['up','down']:
        p=alt[task]; t=p['time']; a=p['intact_side']['GRF_Z']; b=p['prosthesis_side']['GRF_Z']
        means=100*np.trapezoid(a/(a+b),t,axis=0)/(t[-1]-t[0])
        results['alternative_segmentation'][task]={'repetitions':t.shape[1],'duration_s':summary(t[-1]-t[0]),'mean_intact_foot_force_share_pct':summary(means)}

(args.output_dir/'pilot_metrics.json').write_text(json.dumps(results,indent=2),encoding='utf-8')
with (args.output_dir/'pilot_trial_metrics.csv').open('w',newline='',encoding='utf-8-sig') as stream:
    writer=csv.DictWriter(stream,fieldnames=list(rows[0])); writer.writeheader();writer.writerows(rows)

plt.rcParams.update({'font.family':'Times New Roman','font.size':12,'axes.titlesize':12,'axes.labelsize':12,'xtick.labelsize':12,'ytick.labelsize':12,'legend.fontsize':12,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
fig, axes=plt.subplots(1,2,figsize=(7.0,1.85))
p=d['up']; phase=p['percent_completion'][:,0]
share=100*p['intact_side']['GRF_Z']/(p['intact_side']['GRF_Z']+p['prosthesis_side']['GRF_Z'])
curves=[share,-p['intact_side']['knee_angle_X']]
labels=['Intact foot-force share (%)','Intact knee flexion (deg)']
for ax,curve,label,color,tag in zip(axes,curves,labels,['#1c5b83','#9a4b20'],['(a)','(b)']):
    mean=np.mean(curve,axis=1);sd=np.std(curve,axis=1,ddof=1)
    ax.fill_between(phase,mean-sd,mean+sd,color=color,alpha=.18,linewidth=0)
    ax.plot(phase,mean,color=color,lw=1.5)
    ax.set_xlim(0,100);ax.set_xticks([0,50,100]);ax.set_xlabel('Stand-up completion (%)',labelpad=1)
    ax.set_title(tag+' '+label,pad=3,loc='left')
    ax.tick_params(length=3,pad=1)
    ax.grid(axis='y',alpha=.15)
axes[0].axhline(50,color='0.4',ls='--',lw=.8)
axes[0].set_ylim(40,105);axes[0].set_yticks([50,75,100])
axes[1].set_ylim(0,110);axes[1].set_yticks([0,50,100])
fig.subplots_adjust(left=.055,right=.970,bottom=.30,top=.83,wspace=.23)
fig.savefig(args.output_dir/'pilot_figure.pdf')
fig.savefig(args.output_dir/'pilot_figure.png',dpi=220)
plt.close(fig)
print(json.dumps(results,indent=2))
