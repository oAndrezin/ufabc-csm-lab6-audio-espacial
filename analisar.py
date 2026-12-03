from pathlib import Path
import wave, struct, hashlib, json, csv
import numpy as np

out=Path('outputs'); out.mkdir(exist_ok=True)
results=[]
def db(x): return float(20*np.log10(x)) if x>0 else None
for name in ['estereo.wav','somround_audio.WAV','foa_audio.WAV']:
 p=Path('originais')/name
 digest=hashlib.sha256(p.read_bytes()).hexdigest()
 chunks=[]
 with p.open('rb') as f:
  f.read(12)
  while h:=f.read(8):
   if len(h)!=8:break
   key,n=struct.unpack('<4sI',h)
   if key!=b'data':
    b=f.read(n); chunks.append({'id':key.decode('ascii','replace'),'size':n,'text':b.decode('utf-8','replace')[:12000] if key in [b'iXML',b'bext',b'LIST'] else ''})
   else:f.seek(n,1)
   if n%2:f.seek(1,1)
 with wave.open(str(p),'rb') as w:
  sr=w.getframerate(); ch=w.getnchannels(); frames=w.getnframes(); bits=w.getsampwidth()*8
  raw=np.frombuffer(w.readframes(frames),dtype=np.uint8).reshape(-1,3)
 v=raw[:,0].astype(np.int32)|(raw[:,1].astype(np.int32)<<8)|(raw[:,2].astype(np.int32)<<16)
 v=np.where(v&0x800000,v-0x1000000,v).reshape(-1,ch)
 x=v.astype(np.float64)/8388608
 rms=np.sqrt(np.mean(x*x,axis=0)); peaks=np.max(np.abs(x),axis=0)
 with np.errstate(invalid='ignore',divide='ignore'):corr=np.corrcoef(x,rowvar=False)
 r=dict(file=name,sample_rate=sr,channels=ch,bits=bits,frames=frames,duration_s=frames/sr,sha256=digest,bytes=p.stat().st_size,chunks=chunks,
  rms_dbfs=[db(z) for z in rms],peak_dbfs=[db(z) for z in peaks],zero_fraction=np.mean(v==0,axis=0).tolist(),rail_samples=np.sum((v==-8388608)|(v==8388607),axis=0).tolist(),correlation=np.round(corr,6).tolist())
 if ch==2:
  m=(x[:,0]+x[:,1])/2; s=(x[:,0]-x[:,1])/2
  r['mid_rms_dbfs']=db(np.sqrt(np.mean(m*m)));r['side_rms_dbfs']=db(np.sqrt(np.mean(s*s)))
  r['side_to_mid_db']=r['side_rms_dbfs']-r['mid_rms_dbfs']
  r['mono_vs_stereo_power_db']=db(np.sqrt(np.mean(m*m)/np.mean(x*x)))
  for fname,y in [('Estereo_Mono.wav',m[:,None]),('Estereo_Largura50.wav',np.column_stack([m+0.5*s,m-0.5*s]))]:
   q=np.rint(y*8388608).clip(-8388608,8388607).astype(np.int32).reshape(-1)
   b=np.column_stack([q&255,(q>>8)&255,(q>>16)&255]).astype(np.uint8).tobytes()
   with wave.open(str(out/fname),'wb') as w:w.setparams((y.shape[1],3,sr,0,'NONE','not compressed'));w.writeframes(b)
  narrow=np.column_stack([m+0.5*s,m-0.5*s]);r['narrow_corr']=float(np.corrcoef(narrow,rowvar=False)[0,1])
  r['narrow_side_to_mid_db']=r['side_to_mid_db']-6.020599913
 block=sr
 with (out/(p.stem+'_rms_1s.csv')).open('w',newline='',encoding='utf-8') as f:
  wr=csv.writer(f);wr.writerow(['inicio_s']+[f'ch{i+1}_rms_dbfs' for i in range(ch)])
  for i in range(0,len(x),block):wr.writerow([i/sr]+[db(z) for z in np.sqrt(np.mean(x[i:i+block]**2,axis=0))])
 results.append(r)
 assert hashlib.sha256(p.read_bytes()).hexdigest()==digest
 print(json.dumps({k:v for k,v in r.items() if k!='chunks'},ensure_ascii=False))
 print('METADATA',json.dumps(chunks,ensure_ascii=False))
(out/'analise_lab6.json').write_text(json.dumps(results,ensure_ascii=False,indent=2),encoding='utf-8')
