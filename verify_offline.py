"""Optical ridge southeast of MLCG 0978. A tidal association remains conditional."""
from pathlib import Path
import json, csv, hashlib
import numpy as np
from scipy import ndimage as ndi
from scipy.optimize import least_squares
from scipy.integrate import quad
from astropy.io import fits

ROOT=Path(__file__).resolve().parent
RAW=ROOT/'input'
OUTPUT=ROOT/'replay'
RA0,DEC0=197.884610,-0.620382
SCALE=0.262
R=148.0
CENTER=(158.,-69.)
LO,HI=30.,70.
# Tangent-plane coordinates E, S are in arcsec east and south of the SDSS fibre.
LENGTH=R*np.deg2rad(HI-LO)
N=12
BANDS=('Hg','Hr','Hz','Lg','Lr','Lz')
FLANKS=(10,14,18,19)
SEALED=14
HALF_WIDTH=4
FLOOR=10**(.4*(22.5-28.0))
GRID_KEYS=('CRVAL1','CRVAL2','CRPIX1','CRPIX2','CD1_1','CD1_2','CD2_1','CD2_2')
def reject(value):
 raise ValueError('Non-finite JSON constant '+value)
def read_json(name):
 return json.loads((RAW/name).read_bytes(),parse_constant=reject)
def read_csv(name):
 with (RAW/name).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def array(rows,name):
 return np.array([float(i[name]) if i[name] not in ('','null','NaN') else np.nan for i in rows])
def es(ra,dec):
 return (np.asarray(ra)-RA0)*(3600*np.cos(np.deg2rad(DEC0))),(DEC0-np.asarray(dec))*3600
def radec(e,s):
 return RA0+e/(3600*np.cos(np.deg2rad(DEC0))),DEC0-s/3600
def mad(x,axis=None):
 return 1.4826*np.median(np.abs(x-np.median(x,axis=axis,keepdims=True)),axis=axis)
def catalog():
 d=read_csv('ls.csv')
 ra,dec=array(d,'ra'),array(d,'dec')
 e,s=es(ra,dec)
 return dict(e=e,s=s,ra=ra,dec=dec,point=np.array([i['type'].strip()=='PSF' for i in d]),r=array(d,'flux_r'),shape=array(d,'shape_r'))
def images():
 cubes=[]
 for key in ['hsc','legacy']:
  data,h=fits.getdata(RAW/(key+'.fits'),header=True)
  assert data.shape==(3,1360,1360) and h['BANDS']=='grz'
  assert abs(h['CD1_1']*3600+SCALE)<1.e-8 and abs(h['CD2_2']*3600-SCALE)<1.e-8
  if cubes:
   assert all(abs(h[k]-prev[k])<1.e-8 for k in GRID_KEYS)
  prev=h
  cubes.append(np.nan_to_num(data.astype(float)))
 origin=np.array([h['CRPIX1']-1,h['CRPIX2']-1])+np.array(es(h['CRVAL1'],h['CRVAL2']))/SCALE
 return np.concatenate(cubes),origin
def refstars(cube,origin,cat):
 # Establish an empirical HSC-to-Legacy aperture conversion on this exact resampling grid.
 xx=origin[0]-cat['e']/SCALE
 yy=origin[1]-cat['s']/SCALE
 refs=[]
 for k in np.flatnonzero(cat['point']&(cat['r']>8)&(cat['r']<305)):
  xc,yc=xx[k],yy[k]
  if min(xc,yc,1359-xc,1359-yc)<40:continue
  if ((np.hypot(xx-xc,yy-yc)*SCALE<7)&(cat['r']>1.5)).sum()>1:continue
  a,b=int(xc),int(yc)
  patch=cube[:,b-37:b+38,a-37:a+38]
  y,x=np.indices(patch.shape[1:]);rad=np.hypot(x+a-37-xc,y+b-37-yc)*SCALE
  c=rad<3.8
  bg=np.median(patch[:,(rad>6)&(rad<9)],axis=1)
  flux=patch[:,c].sum(axis=1)-c.sum()*bg
  if min(flux)<=0 or not .72<flux[4]/cat['r'][k]<1.27:continue
  fc=np.maximum(0,patch[:,c]-bg[:,None])
  cen=np.column_stack([fc@x[c],fc@y[c]])/fc.sum(axis=1)[:,None]
  dxy=(cen[1]-cen[4])*SCALE
  refs.append([cat['ra'][k],cat['dec'][k],cat['r'][k],*flux,*dxy])
 refs=np.array(refs)
 assert len(refs)>=6
 response=refs[:,3:6]/refs[:,6:9]
 ratio=np.median(response,axis=0)
 return refs,ratio,mad(response,axis=0)/ratio
def build_mask(cube,origin,cat):
 # Exclude compact catalog entries, then unresolved peaks independent of their identification.
 n=cube.shape[1]
 mask=np.zeros((n,n),bool)
 y,x=np.indices(mask.shape)
 for e,s,f,shape in zip(cat['e'],cat['s'],cat['r'],cat['shape']):
  cx,cy=origin[0]-e/SCALE,origin[1]-s/SCALE
  rr=min(45.,1.60+.32*np.sqrt(max(f,0))+min(6.,shape))/SCALE
  if max(cx,cy)>n+rr or min(cx,cy)<-rr:continue
  i,j=int(cx),int(cy);r=int(np.ceil(rr))+1
  sl=np.s_[max(j-r,0):j+r+1,max(i-r,0):i+r+1]
  mask[sl]|=(x[sl]-cx)**2+(y[sl]-cy)**2<rr**2
 peak=np.zeros_like(mask)
 for b in cube[:3]:
  hp=ndi.gaussian_filter(b,1.35)-ndi.gaussian_filter(b,3.8)
  tmp=hp>(np.median(hp)+6*mad(hp))
  peak|=tmp&(ndi.uniform_filter(tmp.astype(float),3)>.36)
 mask|=ndi.distance_transform_edt(~peak)*SCALE<1.38
 return mask
def arc(a,dr=0):
 t=np.deg2rad(a)
 return CENTER[0]-(R+dr)*np.cos(t),CENTER[1]+(R+dr)*np.sin(t)
def position(e,s,pose=None):
 if pose is None:return e,s
 me,ms=arc((LO+HI)/2)
 c,sn=np.cos(pose[2]),np.sin(pose[2])
 return pose[0]+c*(e-me)-sn*(s-ms),pose[1]+sn*(e-me)+c*(s-ms)
def pixels(a,dr,origin,pose=None):
 e,s=position(*arc(a,dr),pose)
 return np.array([origin[1]-s/SCALE,origin[0]-e/SCALE])
def sample(cube,mask,origin,pose=None,extent=21):
 aa=LO+(np.arange(N*24)+.5)*(HI-LO)/(N*24)
 rr=np.arange(-extent,extent+.01,.5)
 ij=pixels(aa[None,:],rr[:,None],origin,pose)
 if ij.min()<1 or ij.max()>1358:return None
 good=ndi.map_coordinates((~mask).astype(np.uint8),ij,order=0)>0
 vals=np.array([ndi.map_coordinates(b,ij,order=1) for b in cube])/SCALE**2
 return aa,rr,good,vals
def apertures(d,flank_distance):
 aa,rr,good,vals=d
 # Always measure both complete 8 arcsec flanks, including their outer edges.
 assert min(-rr[0],rr[-1])>=flank_distance+HALF_WIDTH
 core=np.abs(rr)<=HALF_WIDTH
 flank=np.abs(np.abs(rr)-flank_distance)<=HALF_WIDTH
 cuts=[core,flank&(rr<0),flank&(rr>0)]
 rows=[];coverage=[]
 for sl in np.split(np.arange(len(aa)),N):
  flux=[];ok=[]
  for k in cuts:
   m=good[:,sl]&k[:,None]
   ok.append(m.sum()/k.sum()/len(sl))
   flux.append(np.median(vals[:,:,sl][:,m],axis=1) if m.any() else np.full(len(vals),np.nan))
  rows.append(flux[0]-.5*(flux[1]+flux[2]))
  coverage.append(ok)
 return np.array(coverage),np.array(rows)
def report(d,flank_distance=SEALED):
 cov,val=apertures(d,flank_distance)
 valid=cov.min(axis=1)>=.28
 if valid.sum()<8:return dict(n=int(valid.sum()),valid=valid,val=val,cov=cov,passed=False,score=-1.)
 flux=np.median(val[valid],axis=0)
 per=(val[:,0]+val[:,1])*.5
 external=(val[:,3]+val[:,4])*.5
 agree=valid&(per>0)&(external>0)
 score=float(min(np.median(per[valid]),np.median(external[valid])))
 # A threshold on surface flux plus local sign agreement. All cuts apply to controls as well.
 passed=bool(score>FLOOR and agree.sum()>=int(np.ceil(.75*valid.sum())) and min(flux[[0,1,3,4]])>0)
 return dict(n=int(valid.sum()),valid=valid,val=val,cov=cov,flux=flux,agree=int(agree.sum()),score=score,passed=passed)
def setup():
 a,origin=images()
 cat=catalog()
 stars,ratio,spread=refstars(a,origin,cat)
 a[:3]/=ratio[:,None,None]
 mask=build_mask(a,origin,cat)
 return a,origin,cat,stars,ratio,spread,mask

def profile(d):
 aa,rr,good,vals=d
 data=np.stack([np.median(vals[:,j,m],axis=1) for j,m in enumerate(good)])
 fits_out=[]
 for b in range(6):
  def model(q):
   h,center,width,bg,slope=q
   return bg+slope*rr+h*np.exp(-.5*((rr-center)/width)**2)
  f=data[:,b]
  sb=mad(f[abs(rr)>=10])
  fit=least_squares(lambda q:(model(q)-f)/max(sb,1.e-6),[.015,0,3,0,0],loss='soft_l1',bounds=([0,-6,1,-1,-1],[1,6,9,1,1]),x_scale='jac')
  h,c,w,y,k=fit.x
  fits_out.append([h,c,w*2.35482,y,k,sb])
 return rr,data,np.array(fits_out)
def poses():
 # Geometry only. Reject any null whose measured strip could intersect the real ridge.
 ee,ss=arc(np.linspace(LO,HI,22))
 for e in [-43.,8.,61.,114.,168.]:
  for s in [-79.,-26.,27.,80.,133.]:
   for k in range(8):
    pose=(e,s,k*np.pi/4)
    u,v=position(ee,ss,pose)
    dist=np.min(np.hypot(u[:,None]-ee,v[:,None]-ss))
    if dist>26:yield pose
def controls(cube,mask,origin,flank_distance=SEALED):
 out=[]
 for pose in poses():
  d=sample(cube,mask,origin,pose,extent=max(21,flank_distance+HALF_WIDTH))
  if d is None:continue
  t=report(d,flank_distance)
  if t['n']<8:continue
  out.append([*pose,t['n'],t['agree'],t['score'],int(t['passed']),*t['flux']])
 return np.asarray(out)
def flank_sensitivity(cube,mask,origin,nominal,ctrl):
 # Re-screen every pose for each sky choice. The eligible set can change.
 rows=[]
 for distance in FLANKS:
  if distance==SEALED:
   t,c=nominal,ctrl
  else:
   t=report(sample(cube,mask,origin,extent=distance+HALF_WIDTH),distance)
   c=controls(cube,mask,origin,distance)
  avg=np.median(.5*(t['val'][t['valid']][:,[0,3]]+t['val'][t['valid']][:,[1,4]]),axis=0)
  assert min(avg)==t['score']
  rows.append(dict(flank_arcsec=distance,sealed=distance==SEALED,usable=t['n'],
                   paired_positive=t['agree'],score=t['score'],floor=FLOOR,
                   above_floor=t['score']>FLOOR,passed=t['passed'],
                   passing_controls=int(c[:,6].sum()),controls=len(c),max_control=float(c[:,5].max()),
                   Hr=float(t['flux'][1]),Lr=float(t['flux'][4]),
                   **{'H_(g+r)/2':float(avg[0]),'L_(g+r)/2':float(avg[1])}))
 return rows
def external_colour(mask,origin,t):
 # The new plane is read after the original grz measurement and mask are fixed.
 name='external_legacy_i.fits'
 plane,h=fits.getdata(RAW/name,header=True)
 ref=fits.getheader(RAW/'legacy.fits')
 assert h['BANDS']=='i' and h['VERSION']=='DR10' and h['SURVEY']=='LegacySurvey'
 assert plane.shape==mask.shape and np.isfinite(plane).all()
 assert all(h[k]==ref[k] for k in (*GRID_KEYS,'CTYPE1','CTYPE2'))
 cov,val=apertures(sample(plane.astype(float)[None],mask,origin),SEALED)
 assert np.array_equal(cov,t['cov'])
 gri=np.column_stack([t['val'][:,3:5],val])[t['valid']]
 g,r,i=fmtmag(np.median(gri,axis=0))
 divider=.43*(g-r)-.06
 # Draw pairs in retained-sector order, wrapping past the last one and skipping gaps.
 n=len(gri)
 draws,seed=16000,0
 starts=np.random.default_rng(seed).integers(n,size=(draws,(n+1)//2))
 indexes=(starts[:,:,None]+np.arange(2)).reshape(draws,-1)[:,:n]%n
 bg,br,bi=fmtmag(np.median(gri[indexes],axis=1)).T
 return val[:,0],dict(file='input/'+name,sha256=sha(RAW/name),external_to_grz=True,
                      used_for_detection=False,contrast_i=float(np.median(gri[:,2])),mu_i_AB=float(i),
                      g_minus_r=float(g-r),r_minus_i=float(r-i),roman_divider=float(divider),
                      bootstrap=dict(draws=draws,seed=seed,block_size=2,retained=n,
                                     r_minus_i_p16_p84=np.percentile(br-bi,[16,84]).tolist(),
                                     relative_to_divider_p16_p84=np.percentile(br-bi-.43*(bg-br)+.06,[16,84]).tolist()),
                      cirrus='Unresolved. Colour and W3 neither establish nor exclude foreground cirrus.')
def inject(cube,origin,cat,pose):
 # Synthetic signal lives on the image grid. Redetect compact peaks on the modified images.
 y,x=np.indices(cube.shape[1:],dtype=float)
 e=(origin[0]-x)*SCALE-pose[0]
 s=(origin[1]-y)*SCALE-pose[1]
 c,sn=np.cos(pose[2]),np.sin(pose[2]);me,ms=arc((LO+HI)/2)
 x=me+e*c+s*sn-CENTER[0];y=ms-e*sn+s*c-CENTER[1]
 rad=np.hypot(x,y)
 ang=np.rad2deg(np.arctan2(y,-x))
 edge=np.clip(np.minimum(ang-LO,HI-ang)/1.5,0,1)
 base=edge*np.exp(-.5*((rad-150)/2.45)**2)*(1+.15*np.sin((ang-LO)*2*np.pi/(HI-LO)))
 synthetic=cube.copy()
 added=np.tile([.010,.022,.032],2)
 for band,peak,psf in zip(synthetic,added,[.82,.76,.80,1.44,1.27,1.19]):
  band+=peak*ndi.gaussian_filter(base,psf/2.35482/SCALE)*SCALE**2
 mask=build_mask(synthetic,origin,cat)
 dat=sample(synthetic,mask,origin,pose)
 p=profile(dat)[2]
 return report(dat),p,added
def w3(w,h,aa,rr,pose=None):
 # Evaluate the IBE SIN projection directly to avoid importing time or ephemeris data.
 e,s=position(*arc(aa[None,:],rr[:,None]),pose)
 ra,dec=radec(e,s)
 dra=np.deg2rad(ra-h['CRVAL1'])
 d0=np.deg2rad(h['CRVAL2']);d=np.deg2rad(dec)
 u=np.cos(d)*np.sin(dra)
 v=np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(dra)
 xi=h['CRPIX1']-1+np.rad2deg(u)/h['CDELT1']
 yi=h['CRPIX2']-1+np.rad2deg(v)/h['CDELT2']
 assert min(xi.min(),yi.min())>=0 and max(xi.max(),yi.max())<min(w.shape)
 image=ndi.map_coordinates(w.astype(float),[yi,xi],order=1)
 stats=[]
 for j in np.split(np.arange(len(aa)),N):
  cuts=[np.abs(rr-2)<=4,np.abs(rr+12)<=4,np.abs(rr-16)<=4]
  a,b,c=[np.median(image[:,j][k]) for k in cuts]
  stats.append(a-(b+c)/2)
 return np.array(stats)
def w3_comparison(d,ctrl):
 # Same optical poses, but all 12 sectors and no optical compact-source mask.
 data,h=fits.getdata(RAW/'w3.fits.gz',header=True)
 assert h['CTYPE1'].endswith('SIN') and h['CTYPE2'].endswith('SIN')
 aa,rr=d[:2]
 target=w3(data,h,aa,rr)
 null=np.array([np.median(w3(data,h,aa,rr,p)) for p in ctrl[:,:3]])
 assert np.isfinite(target).all() and np.isfinite(null).all()
 return target,null
def skychecks():
 g=read_csv('stars.csv')
 e,s=es(array(g,'ra'),array(g,'dec'))
 r=np.hypot(e-CENTER[0],s-CENTER[1])
 a=np.rad2deg(np.arctan2(s-CENTER[1],CENTER[0]-e))
 on=(a>=LO)&(a<=HI)&(np.abs(r-R)<6.)
 v=read_csv('desi.csv')
 de,ds=es(array(v,'ra'),array(v,'dec'))
 dr=np.hypot(de-CENTER[0],ds-CENTER[1])
 da=np.rad2deg(np.arctan2(ds-CENTER[1],CENTER[0]-de))
 hit=(da>=LO)&(da<=HI)&(np.abs(dr-R)<7.)
 return dict(gaia_rows=len(g),gaia_on=int(on.sum()),closest_center_arcsec=float(min(r)),closest_center_G=float(array(g,'g')[r.argmin()]),closest_bright_center_arcsec=float(min(r[array(g,'g')<17])),desi_on=int(hit.sum()))
def context():
 with fits.open(RAW/'field_sdss_spec.fits',memmap=False) as ff:
  z=float(ff[2].data['Z'][0])
  assert int(ff[2].data['ZWARNING'][0])==0
  assert abs(ff[0].header['PLUG_RA']-RA0)<.00015 and abs(ff[0].header['PLUG_DEC']-DEC0)<.00015
  t=ff[1].data
  wave=10.**t['loglam'].astype(float);flux=t['flux'].astype(float)
  iv=t['ivar'].astype(float)
 # Independent narrow-line redshift from SDSS coadd rather than from the table alone.
 labs=np.array([6549.86,6564.61,6585.27])
 m=(wave>6770)&(wave<6920)&(iv>0)
 w=wave[m]
 def spec(q):
  red,disp,b0,b1,ha,nit=q
  arg=(w[:,None]-labs*(1+red))/disp
  return b0+b1*(w-6840)+np.exp(-.5*arg**2)@np.array([nit/2.96,ha,nit])
 res=least_squares(lambda q:(spec(q)-flux[m])*np.sqrt(iv[m]),[.041,2.,np.median(flux[m]),0,4.,2.],bounds=([.039,.95,-500,-50,0,0],[.044,10,500,50,500,500]),x_scale='jac')
 v=read_csv('desi.csv')
 def desiz(tid):
  row=next(i for i in v if i['targetid']==str(tid))
  assert int(row['zwarn'])==0 and float(row['deltachi2'])>25
  return float(row['z'])
 zd=desiz(39627775966972540);zn=desiz(39627775966972567);zb=desiz(39627769927175975)
 vc=299792.458
 da=vc/70/(1+z)*quad(lambda t:1/np.sqrt(.3*(1+t)**3+.7),0,z)[0]
 scale=da*1000*np.pi/(180*3600)
 return dict(z_sdss=z,z_lines=float(res.x[0]),z_desi=zd,z_north=zn,z_background=zb,dv_kms=(zn-zd)*vc/(1+zd),scale_kpc_arcsec=scale,conditional_kpc=scale*LENGTH),[w,flux[m],spec(res.x)]

def angular_distance(ra,dec,center):
 t,d=np.deg2rad(ra-center[0]),np.deg2rad(dec)
 d0=np.deg2rad(center[1])
 return np.rad2deg(2*np.arcsin(np.sqrt(np.clip(np.sin((d-d0)/2)**2+np.cos(d)*np.cos(d0)*np.sin(t/2)**2,0,1))))
def vizier_rows(file,table):
 # Each ASU TSV table starts with names, units and a dashed separator.
 lines=(RAW/file).read_text('utf-8').split('#Table\t'+table+':',1)[1].split('#Table',1)[0].splitlines()
 data=[line for line in lines if line.strip() and not line.startswith('#')]
 names=data[0].split('\t')
 return [dict(zip(names,(s.strip() for s in line.split('\t')),strict=True)) for line in data[3:]]
def priority():
 info=read_json('priority.json')
 # Keep the 43 original search forms distinct from newly verified associations.
 members=vizier_rows('viz_J_ApJS_269_3.tsv','J_ApJS_269_3_sga2020')
 ids={m['Name']:m['ID'] for m in members if m['Group']=='PGC1139156_GROUP'}
 assert ids['PGC1138789']=='1428122' and set(ids)=={'PGC1138789','PGC1139156','PGC045785'}
 pairs=vizier_rows('viz_J_MNRAS_464_3882_table2.tsv','J_MNRAS_464_3882_table2')
 pair=next(p for p in pairs if p['Name1']=='nyu78074' and p['Name2']=='nyu78075')
 assert pair['Type1']=='I'
 middle=radec(*arc((LO+HI)/2))
 a=fits.getdata(RAW/'Desmons.fits',1)
 dist=angular_distance(a['ra'],a['dec'],middle)
 r=dict(desmons_rows=len(a),desmons_nearest_deg=float(dist.min()),skydex_catalog_rows=0,skydex_nearest_deg=180.,
        distance_origin='Template midpoint',skydex_scope='Four historical CSVs, distinct from the R1 hunt list in V0.md',
        sga_ids_in_PGC1139156_GROUP=ids,weston_2017=dict(northern_pair=[pair['Name1'],pair['Name2']],type=pair['Type1']))
 for p in sorted(RAW.glob('sky_*.csv')):
  x=read_csv(p.name)
  pre='catalog_' if 'catalog_ra_deg' in x[0] else ''
  r['skydex_catalog_rows']+=len(x)
  r['skydex_nearest_deg']=min(r['skydex_nearest_deg'],float(angular_distance(array(x,pre+'ra_deg'),array(x,pre+'dec_deg'),middle).min()))
 r['aliases']=len(info['aliases'])
 r['aliases_scope']='Original frozen search only'
 assert not info['hits'] and not info['index']['absent']
 assert r['desmons_nearest_deg']>.055 and r['skydex_nearest_deg']>.055 and r['skydex_catalog_rows']==27
 return r
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def integrity():
 m=read_json('hashes.json')
 files={p.relative_to(RAW).as_posix() for p in RAW.rglob('*') if p.is_file()}
 if files!=set(m)|{'hashes.json'} or 'hashes.json' in m:
  raise ValueError('Input inventory differs from hashes.json')
 for name,expected in m.items():
  if sha(RAW/name)!=expected:raise ValueError('Input hash failed for '+name)
  if name.endswith('.json'):read_json(name)
 for name,record in read_json('sources.json').items():
  if m[name]!=record['sha256'] or (RAW/name).stat().st_size!=record['size']:
   raise ValueError('Source provenance failed for '+name)
 return len(m)
def savecsv(name,header,rows):
 with (OUTPUT/name).open('w',encoding='utf-8',newline='') as fp:
  w=csv.writer(fp,lineterminator='\n')
  w.writerow(header)
  for row in rows:w.writerow([format(float(x),'.10g') if isinstance(x,(float,np.floating)) else str(x) for x in row])
def fmtmag(x):return 22.5-2.5*np.log10(x)
def smooth_display(image,mask):
 # Use the same on-sky Gaussian for both displays. A soft finder mask keeps
 # the galaxies visible. Only unmasked light contributes to the strip.
 def parts(keep):
  def blur(x):return ndi.gaussian_filter(x,1.21/SCALE)
  return blur(np.where(keep,image,0.)),blur(keep.astype(float))
 num,den=parts(~mask)
 sn,sd=parts(mask)
 finder=(num+.25*sn)/(den+.25*sd)
 return finder,num,den
def draw(cube,o,mask,t,prof,d,ctrl,add,gr):
 import matplotlib
 matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 from matplotlib import colors as mc
 ink='#eceae4';blue='#84bfe9';orange='#e5c28c';cyan='#8decfa'
 bg='#080b10';stone='#b9c3cb'
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
                      'axes.spines.right':False,'axes.labelcolor':ink,'axes.edgecolor':'#71808b',
                      'xtick.color':stone,'ytick.color':stone,'axes.titlecolor':ink,'text.color':ink,
                      'figure.facecolor':bg,'axes.facecolor':bg,'savefig.facecolor':bg})
 cmap=mc.LinearSegmentedColormap.from_list('ink',['#060e1a','#223244','#677582','#b3bab4','#e4d8b8','#fff5d5','#ffffff'])
 extent=[(o[0]+.5)*SCALE,(o[0]-1359.5)*SCALE,(o[1]+.5)*SCALE,(o[1]-1359.5)*SCALE]
 fig=plt.figure(figsize=(13.2,8.35))
 fig.text(.063,.938,'An optical ridge southeast of MLCG 0978, possibly tidal',fontsize=20,weight='bold')
 fig.text(.063,.898,'Ticks bracket the 103.32 arcsec track. North is up and east is left. The diffuse light has no direct redshift.',fontsize=11,color=stone)
 aa,rr,good,_=d
 for j,(im,title) in enumerate([(cube[:2],'Subaru HSC-SSP PDR3'),(cube[3:5],'DECam Legacy DR10')]):
  ax=fig.add_axes([.064+.491*j,.386,.421,.452])
  sky,num,den=smooth_display(im.mean(axis=0)/SCALE**2,mask)
  offset=np.median(sky[~mask])
  sky=sky-offset
  if j==0:
   ij=pixels(aa[None,:],rr[:,None],o)
   weight=ndi.map_coordinates(den,ij,order=1)
   signal=ndi.map_coordinates(num,ij,order=1)
   assert weight[good].min()>0
   display=np.divide(signal,weight,out=np.zeros_like(signal),where=good)-offset
  ax.imshow(np.arcsinh(sky/.005),cmap=cmap,extent=extent,origin='lower',vmin=-.8,vmax=4.75,interpolation='bilinear')
  ax.set(xlim=(155,-38),ylim=(100,-43))
  ax.set_title(title+'   /   (g+r)/2',loc='left',fontsize=12,weight='bold',pad=8)
  for a in (LO,HI):
   for y0 in (8,-10):
    e,s=arc(a,np.array([y0,y0+np.sign(y0)*7]))
    ax.plot(e,s,color=cyan,lw=2.3)
  # Put the angular scale next to the panel heading, clear of the stars.
  ax.plot([1-30/193,1],[1.042,1.042],transform=ax.transAxes,color=ink,lw=2,solid_capstyle='butt',clip_on=False)
  ax.text(.825,1.042,'30 arcsec',transform=ax.transAxes,color=stone,ha='right',va='center',fontsize=9)
  ax.set_xticks([]);ax.set_yticks([])
  if j==0:
   ax.annotate('SDSS fibre',xy=(0,0),xytext=(-24,29),color=cyan,ha='right',fontsize=9,bbox=dict(facecolor='#081626',alpha=.86,pad=2,edgecolor='none'),arrowprops=dict(arrowstyle='->',lw=1.1,color=cyan))
 ax=fig.add_axes([.063,.11,.43,.187])
 ax.set_facecolor('#85919b')
 ax.imshow(np.ma.array(display,mask=~good),origin='lower',extent=(0,LENGTH,-21.25,21.25),aspect='auto',cmap=cmap,vmin=-.006,vmax=.032,interpolation='nearest')
 for y in [-4,4]:ax.axhline(y,color=cyan,ls='--',lw=.8)
 for x in np.linspace(0,LENGTH,N+1):ax.axvline(x,color='white',lw=.6,alpha=.45)
 ax.set_title('Subaru strip along the ridge   /   (g+r)/2',loc='left',weight='bold',pad=10,fontsize=12)
 ax.set_xlabel('Distance along the template (arcsec)');ax.set_ylabel('Offset (arcsec)')
 ax=fig.add_axes([.573,.11,.387,.187])
 rr,data,pr=prof
 for k,cc,lbl in [(1,blue,'Subaru'),(4,orange,'Legacy')]:
  h,c,w,y,k0=pr[k,:5]
  ax.plot(rr,1000*(data[:,k]-y-k0*rr),color=cc,alpha=.35,lw=1)
  ax.plot(rr,1000*h*np.exp(-.5*((rr-c)/(w/2.35482))**2),color=cc,lw=2.4,label=lbl)
 ax.axhline(0,color='#89939f',lw=.9);ax.axvspan(-4,4,color='#708f9c',alpha=.16)
 ax.set_xlim(-21,21)
 ax.set_title('Observed r profiles and Gaussian fits',loc='left',weight='bold',pad=10,fontsize=12)
 ax.legend(frameon=False,fontsize=8,loc='upper left')
 ax.set_xlabel('Offset from fixed template (arcsec)');ax.set_ylabel('10$^{-3}$ nMgy / arcsec$^2$')
 fig.text(.064,.025,'Finders and strip use mask-normalized smoothing (sigma 1.21 arcsec). Gray gaps mark masked sources. Group membership is unconfirmed.',fontsize=9,color=stone)
 fig.savefig(OUTPUT/'arc.png',dpi=151)
 plt.close(fig)
 fig=plt.figure(figsize=(12.7,8.8))
 fig.text(.085,.937,'The optical ridge near MLCG 0978 has no secure distance',fontsize=18.5,weight='bold')
 fig.text(.085,.895,'All 11 usable sectors show excess light in both cameras with sky bands at ±14 arcsec. The tidal association remains conditional.',fontsize=10.3,color=stone)
 ax=fig.add_axes([.088,.565,.402,.228])
 x=np.arange(N)+1
 for b,col,lab,delta in [(0,blue,'Subaru',-.15),(3,orange,'Legacy',.15)]:
  val=np.mean(t['val'][:,b:b+2],axis=1)*1000
  ax.scatter(x[t['valid']]+delta,val[t['valid']],s=40,c=col,label=lab)
 for v in x[~t['valid']]:ax.axvspan(v-.47,v+.47,color='#28323b')
 ax.axhline(0,color='#8f9ea9',lw=1)
 ax.set_title('Local (g+r)/2 contrast by sector',loc='left',weight='bold',pad=10,fontsize=12)
 ax.set(xlim=(.5,12.5),xticks=x,xlabel='Sector along arc',ylabel='10$^{-3}$ nMgy / arcsec$^2$')
 ax.legend(frameon=False,fontsize=9,loc='upper left',ncol=2)
 ax.set_ylim(min(-1,ax.get_ylim()[0]),max(ax.get_ylim()[1]*1.27,20))
 ax=fig.add_axes([.592,.565,.366,.228])
 ax.hist(1000*ctrl[:,5],bins=19,color='#8198a6',label=f'{len(ctrl)} controls')
 ax.axvline(1000*FLOOR,color=ink,ls='--',label='Flux floor')
 ax.axvline(t['score']*1000,color=blue,lw=2.6,label='Ridge')
 ax.axvline(add['score']*1000,color=orange,lw=2.6,label='Injection')
 ax.set_title('Matched controls and one injection',loc='left',weight='bold',pad=10,fontsize=12)
 ax.set_xlabel('Lower camera median of (g+r)/2 (10$^{-3}$ nMgy / arcsec$^2$)');ax.set_ylabel('Count')
 ax.legend(frameon=False,fontsize=8.2,loc='upper left',bbox_to_anchor=(.45,1.0))
 ax=fig.add_axes([.088,.166,.402,.237])
 x=np.arange(3)
 for k,col,lab,dl in [(0,blue,'Subaru',-.09),(3,orange,'Legacy',.09)]:
  ax.errorbar(x+dl,t['flux'][k:k+3]*1000,yerr=mad(ctrl[:,7+k:10+k],axis=0)*1000,fmt='o',ms=7,capsize=4,lw=1.5,color=col,label=lab)
 ax.set_xticks(x,['g','r','z']);ax.set_xlim(-.4,2.4);ax.set_ylim(bottom=0)
 ax.set_ylabel('10$^{-3}$ nMgy / arcsec$^2$');ax.set_xlabel('Band')
 ax.legend(frameon=False,fontsize=9,loc='upper left')
 ax.set_title('Source-masked arc photometry',loc='left',weight='bold',pad=10,fontsize=12)
 ax=fig.add_axes([.592,.166,.366,.237])
 w,flux,model=gr
 ax.plot(w,flux,color=blue,lw=1.2,label='SDSS fibre')
 ax.plot(w,model,color=orange,lw=1.5,label='Line fit')
 ax.set_title('Galaxy spectrum near H alpha',loc='left',weight='bold',pad=10,fontsize=12)
 ax.set_xlabel('Observed wavelength (Angstrom)');ax.set_ylabel('Flux density (SDSS units)')
 ax.set_xlim(6770,6920);ax.legend(frameon=False,fontsize=8.5,loc='upper left')
 fig.text(.087,.056,'Sector 10 lacks usable area. Bars show scaled MAD across overlapping controls and omit calibration and sky-model uncertainties.',fontsize=9.2,color=stone)
 fig.text(.087,.028,'The spectrum samples a galaxy. The diffuse light has no direct redshift. The ridge falls below the flux floor with flanks at ±18 arcsec.',fontsize=9.2,color=stone)
 fig.savefig(OUTPUT/'checks.png',dpi=147)
 plt.close(fig)

def run():
 nfiles=integrity()
 matches=priority()
 cube,o,cat,stars,rat,scatter,mask=setup()
 d=sample(cube,mask,o)
 t=report(d)
 prof=profile(d)
 pr=prof[2]
 ctrl=controls(cube,mask,o)
 # The first eligible geometry is selected in fixed coordinate order, before its score is read.
 pose=ctrl[0,:3]
 add,pa,heights=inject(cube,o,cat,pose)
 flank_rows=flank_sensitivity(cube,mask,o,t,ctrl)
 i_sectors,colour=external_colour(mask,o,t)
 w,w_control=w3_comparison(d,ctrl)
 sky=skychecks()
 gal,spec=context()
 groups=vizier_rows('viz_J_ApJS_225_23.tsv','J_ApJS_225_23_table1')
 gal['z_group']=float(next(g['z'] for g in groups if g['MLCG']=='0978'))
 gal['length_assumption']='If associated, use southern SDSS galaxy z_sdss as distance proxy for projected template length.'
 gal['diffuse_light_redshift']=None
 mag=fmtmag(t['flux'])
 nfalse=int(np.sum(ctrl[:,6]))
 assert t['passed'] and t['n']==t['agree']==11
 assert nfalse==0 and len(ctrl)==132 and t['score']>ctrl[:,5].max()
 assert [row['above_floor'] for row in flank_rows]==[True,True,False,False]
 assert all(r['paired_positive']==r['usable']==11 and r['passing_controls']==0 for r in flank_rows)
 assert [row['controls'] for row in flank_rows]==[134,132,126,126]
 assert add['passed'] and abs(pa[1,1]-2)<1.5 and abs(pa[4,1]-2)<1.5
 assert max(abs(pa[[1,4],0]/heights[[1,4]]-1))<.35
 assert min(pr[[0,1,3,4],0])>.003 and abs(pr[1,1]-pr[4,1])<2
 assert abs(gal['z_sdss']-gal['z_desi'])<.0005 and abs(gal['z_lines']-gal['z_sdss'])<.0005
 assert sky['gaia_on']==0 and sky['desi_on']==0 and abs(np.median(w))<mad(w)
 OUTPUT.mkdir(exist_ok=True)
 angles=LO+(np.arange(N)+.5)*(HI-LO)/N
 ee,ss=arc(angles)
 ra,dec=radec(ee,ss)
 averages=.5*(t['val'][:,[0,3]]+t['val'][:,[1,4]])
 savecsv('sectors.csv',['index','angle_deg','east_as','south_as','ra_deg','dec_deg','usable',
                       'core_fraction','in_fraction','out_fraction',*BANDS,'WISE_W3_DN',
                       'H_(g+r)/2','L_(g+r)/2','Li_external'],
         np.column_stack([np.arange(1,N+1),angles,ee,ss,ra,dec,t['valid'],t['cov'],t['val'],w,averages,i_sectors]))
 savecsv('profile.csv',['offset_arcsec',*BANDS],np.column_stack([prof[0],prof[1]]))
 savecsv('nulls.csv',['mid_east_as','mid_south_as','rot_rad','usable','agree','score','passed',
                     *BANDS,'WISE_W3_DN'],np.column_stack([ctrl,w_control]))
 savecsv('flank_sensitivity.csv',list(flank_rows[0]),[list(row.values()) for row in flank_rows])
 savecsv('calibration.csv',['ra_deg','dec_deg','cat_r',*BANDS,'dx_r_arcsec','dy_r_arcsec'],stars)
 savecsv('band_summary.csv',['band','contrast','mu_AB','null_MAD','height','radial_offset','FWHM_arcsec',
                            'background','slope','noise','in_peak','out_peak','out_offset','out_FWHM'],
         [[band,t['flux'][j],mag[j],mad(ctrl[:,7+j]),*pr[j],heights[j],*pa[j,:3]] for j,band in enumerate(BANDS)])
 summary=dict(
    subject='Optical ridge southeast of MLCG 0978. Tidal association is conditional.',
    imaging_grade='A · E2 · [OBJ]',conditional_tidal_grade='B · E1 · [OBJ]',
    scope='Resolved HSC-SSP and DECam Legacy DR10 geometry and local contrast. The diffuse light has no direct spectroscopic redshift.',
    priority_scope='Only this masked southeast track. No claim of first group interaction evidence.',
    inputs=nfiles,section_arcsec=LENGTH,geometry=dict(ra0=RA0,dec0=DEC0,E0=CENTER[0],S0=CENTER[1],R=R,lo=LO,hi=HI),
    source_mask_fraction=float(mask.mean()),contrast_unit='nMgy/arcsec^2',
    photometry=dict(bands=list(BANDS),references=len(stars),relative_scale=rat.tolist(),
                    relative_scatter=scatter.tolist(),registration_median_as=np.median(stars[:,-2:],axis=0).tolist(),
                    mu=mag.tolist(),gr=(mag[[0,3]]-mag[[1,4]]).tolist(),HSC_minus_Legacy_grz_mag=(mag[:3]-mag[3:]).tolist(),
                    centers_arcsec=pr[:,1].tolist(),FWHM_arcsec=pr[:,2].tolist()),
    detection=dict(usable=t['n'],paired_positive=t['agree'],score=t['score'],passed=t['passed'],
                   definition='Lower of the two camera medians of sector (g+r)/2 contrasts',
                   floor=FLOOR,sealed_flank_arcsec=SEALED,zone_half_width_arcsec=HALF_WIDTH),
    flank_sensitivity=flank_rows,external_legacy_i=colour,
    nulls=dict(tested=len(ctrl),passed=nfalse,max_score=float(ctrl[:,5].max()),median=float(np.median(ctrl[:,5])),
               distinct_midpoints=int(len(np.unique(ctrl[:,:2],axis=0)))),
    injection=dict(position=pose.tolist(),score=add['score'],passed=add['passed'],usable=add['n'],paired_positive=add['agree'],
                   recovered_peak=pa[:,0].tolist(),inserted_peak=heights.tolist()),
    w3_median_DN=float(np.median(w)),w3_mad_DN=float(mad(w)),
    w3_controls=dict(tested=len(w_control),median_DN=float(np.median(w_control)),scaled_mad_DN=float(mad(w_control)),
                     at_least_target=int((w_control>=np.median(w)).sum()),calibrated_optical_to_W3_veto=False),
    sky=sky,galaxy=gal,catalogs=matches,
    external_checks='R1 PS1 and SDSS DR17 imaging results are documented separately in input/r1_context.json and are outside this replay.')
 (OUTPUT/'summary.json').write_text(json.dumps(summary,indent=2,sort_keys=True,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf-8',newline='\n')
 draw(cube,o,mask,t,prof,d,ctrl,add,spec)
 print('PASS  Optical ridge southeast of MLCG 0978 (association conditional)  |  inputs %d  |  positive %d/%d  |  controls %d/%d  |  injection recovered'%(nfiles,t['agree'],t['n'],nfalse,len(ctrl)))
if __name__=='__main__':run()
