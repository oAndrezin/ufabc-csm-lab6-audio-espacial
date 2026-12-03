import sys
from pathlib import Path
sys.path.insert(0,str(Path('work/pylibs').resolve()))
import numpy as np
import scipy
from scipy.io import wavfile
from scipy.signal import resample_poly, fftconvolve, welch
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import json, wave, hashlib, shutil
out=Path('outputs'); media=out/'audios';media.mkdir(exist_ok=True)
figs=out/'figuras';figs.mkdir(exist_ok=True)
def read(p):
 sr,x=wavfile.read(p);return sr,x.astype(np.float64)/2147483648
def write(p,x,sr):
 if x.ndim==1:x=x[:,None]
 assert np.max(np.abs(x))<1
 q=np.rint(x*8388608).clip(-8388608,8388607).astype(np.int32).reshape(-1)
 b=np.column_stack([q&255,(q>>8)&255,(q>>16)&255]).astype(np.uint8).tobytes()
 with wave.open(str(p),'wb') as w:w.setparams((x.shape[1],3,sr,0,'NONE','not compressed'));w.writeframes(b)
def rmsdb(x):return 10*np.log10(np.mean(x*x,axis=0)+1e-30)
results=json.loads((out/'analise_lab6.json').read_text(encoding='utf-8'))
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'figure.facecolor':'white'})
colors=['#176b87','#bc5b17','#24884a','#863b94','#a62e4c','#6d6d1e','#396ac4','#555555']
fig,axs=plt.subplots(3,1,figsize=(12,12),layout='constrained')
spectral=[]
for k,r in enumerate(results):
 sr,x=read(Path('originais')/r['file']); labels=['L','R'] if k==0 else (['W','Y','Z','X'] if k==2 else [f'CH{i+1}' for i in range(8)])
 bs=round(sr*.1); n=len(x)//bs; t=(np.arange(n)+.5)*bs/sr; level=10*np.log10(np.mean(x[:n*bs].reshape(n,bs,-1)**2,axis=1)+1e-30)
 for c,label in enumerate(labels):axs[k].plot(t,level[:,c],lw=1,color=colors[c],label=label)
 axs[k].set(title=r['file'],xlabel='Tempo (s)',ylabel='RMS em blocos de 100 ms (dBFS)',ylim=(-100,0));axs[k].legend(ncol=len(labels),loc='upper right');axs[k].grid(alpha=.15)
 # Welch: all samples, Hann, 4096, 50% overlap, per-Hz power spectral density.
 f,p=welch(x,fs=sr,window='hann',nperseg=4096,noverlap=2048,axis=0,detrend='constant',scaling='density')
 np.savez_compressed(out/(Path(r['file']).stem+'_welch.npz'),f=f,psd=p)
 bands={}
 for lo,hi in [(20,200),(200,4000),(4000,20000)]:
  mask=(f>=lo)&(f<hi);bands[f'{lo}-{hi}Hz']=(p[mask].sum(axis=0)*(f[1]-f[0])).tolist()
 spectral.append({'file':r['file'],'band_power':bands,'dc_offset':np.mean(x,axis=0).tolist()})
 if k==0:
  write(media/'Estereo_L_original.wav',x[:,0],sr);write(media/'Estereo_R_original.wav',x[:,1],sr)
 if k==1:
  for c in range(8):write(media/f'Surround_CH{c+1:02d}_isolado.wav',x[:,c],sr)
fig.suptitle('Lab 6 | Evolução temporal dos níveis digitais',fontsize=18,fontweight='bold');fig.savefig(figs/'01_niveis_temporais.png',dpi=160);plt.close(fig)
fig,axs=plt.subplots(1,3,figsize=(15,5),layout='constrained')
for ax,r in zip(axs,results):
 c=np.array(r['correlation']);im=ax.imshow(c,vmin=-1,vmax=1,cmap='RdBu_r');labels=['L','R'] if len(c)==2 else (['W','Y','Z','X'] if len(c)==4 else [str(i+1) for i in range(8)])
 ax.set_xticks(range(len(c)),labels);ax.set_yticks(range(len(c)),labels);ax.set_title(r['file'])
 for i in range(len(c)):
  for j in range(len(c)):ax.text(j,i,f'{c[i,j]:.2f}',ha='center',va='center',fontsize=8,color='white' if abs(c[i,j])>.6 else 'black')
fig.colorbar(im,ax=axs,label='Correlação de Pearson');fig.suptitle('Correlação entre canais | arquivo integral',fontsize=17);fig.savefig(figs/'02_correlacoes.png',dpi=160);plt.close(fig)
fig,axs=plt.subplots(3,1,figsize=(12,11),layout='constrained')
for ax,r in zip(axs,results):
 z=np.load(out/(Path(r['file']).stem+'_welch.npz'));f=z['f'];p=z['psd'];labels=['L','R'] if p.shape[1]==2 else (['W','Y','Z','X'] if p.shape[1]==4 else [f'CH{i+1}' for i in range(8)])
 for c,label in enumerate(labels):ax.semilogx(f[1:],10*np.log10(p[1:,c]+1e-30),color=colors[c],lw=1,label=label)
 ax.set(xlim=(20,20000),ylim=(-150,-30),xlabel='Frequência (Hz)',ylabel='PSD (dBFS²/Hz)',title=r['file']);ax.grid(alpha=.15);ax.legend(ncol=len(labels))
fig.suptitle('Espectros médios | Welch, Hann, 4096 amostras, 50% de sobreposição',fontsize=15);fig.savefig(figs/'03_espectros.png',dpi=160);plt.close(fig)
sr,a=read(Path('originais/foa_audio.WAV'))
ir_sr,h=wavfile.read('work/irsOrd1.wav');ir_dtype=h.dtype
if np.issubdtype(ir_dtype,np.integer): h=h.astype(np.float64)/(2**(8*ir_dtype.itemsize-1))
else: h=h.astype(np.float64)
assert h.shape[1]==4
h=h[:236]*.3
if ir_sr!=sr:h=resample_poly(h,sr//np.gcd(sr,ir_sr),ir_sr//np.gcd(sr,ir_sr),axis=0)*(ir_sr/sr)
# IEM first-order mapping: mid components 0,2,3; side 1. SN3D -> N3D sqrt(3).
def rotate(a,deg):
 t=np.deg2rad(deg);b=a.copy();b[:,3]=np.cos(t)*a[:,3]-np.sin(t)*a[:,1];b[:,1]=np.sin(t)*a[:,3]+np.cos(t)*a[:,1];return b
def decode(b):
 b=b*np.array([1,np.sqrt(3),np.sqrt(3),np.sqrt(3)])
 conv=[fftconvolve(b[:,c],h[:,c]) for c in range(4)]
 mid=conv[0]+conv[2]+conv[3];side=conv[1];return np.column_stack([mid+side,mid-side])
rendered={d:decode(rotate(a,d)) for d in [0,90,180,270]}
maxpeak=max(np.max(np.abs(v)) for v in rendered.values());gain=10**(-3/20)/maxpeak
validation={'iem_commit':json.loads(Path('work/iem_commit.json').read_text())['id'],'ir_sha256':hashlib.sha256(Path('work/irsOrd1.wav').read_bytes()).hexdigest(),'ir_original_rate':int(ir_sr),'ir_resampled_length':len(h),'common_gain_db':float(20*np.log10(gain)),'numpy':np.__version__,'scipy':scipy.__version__,'renderings':[]}
for d,y in rendered.items():
 y*=gain;p=media/f'FOA_Binaural_{d:03d}graus.wav';write(p,y,sr)
 sr2,z=read(p);assert sr2==sr and len(z)==len(a)+len(h)-1 and z.shape[1]==2 and np.max(np.abs(z))<1
 validation['renderings'].append({'degrees':d,'frames':len(z),'duration_s':len(z)/sr,'rms_dbfs':rmsdb(z).tolist(),'peak_dbfs':float(20*np.log10(np.max(np.abs(z)))),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
# Synthetic frontal plane-wave impulse: verifies relative orientation, not recorded physical source.
s=np.zeros((1024,4));s[0]=[1,0,0,1]
tests=[]
for d in [0,90,180,270]:
 y=decode(rotate(s,d));tests.append({'degrees':d,'L_minus_R_energy_db':float(rmsdb(y)[0]-rmsdb(y)[1])})
validation['synthetic_front_tests']=tests
assert abs(tests[0]['L_minus_R_energy_db'])<1e-6 and tests[1]['L_minus_R_energy_db']>0 and tests[3]['L_minus_R_energy_db']<0
assert np.max(np.abs(rotate(rotate(a,90),270)-a))<1e-12
(out/'binaural_validacao.json').write_text(json.dumps(validation,indent=2),encoding='utf-8')
(out/'analise_espectral.json').write_text(json.dumps(spectral,indent=2),encoding='utf-8')
fig,ax=plt.subplots(figsize=(10,5),layout='constrained');pos=np.arange(4);vals=np.array([r['rms_dbfs'] for r in validation['renderings']]);ax.bar(pos-.18,vals[:,0],.36,label='Ouvido L',color=colors[0]);ax.bar(pos+.18,vals[:,1],.36,label='Ouvido R',color=colors[1]);ax.set(xticks=pos,xticklabels=['0°','90°','180°','270°'],ylabel='RMS (dBFS)',title='FOA binaural | mesmo ganho nas quatro orientações',ylim=(-50,0));ax.legend();ax.grid(axis='y',alpha=.15);fig.savefig(figs/'04_binaurais.png',dpi=160);plt.close(fig)
for p in out.glob('Estereo_*.wav'):shutil.copy2(p,media/p.name)
print(json.dumps(validation,indent=2))
