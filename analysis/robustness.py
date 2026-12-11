import numpy as np, json, os
from osgeo import gdal
from scipy import stats as st
P=r"C:\Users\PETER DOMINIC\Documents\Kabacan_River_Twin"; S=P+r"\data\supermap_out"; O=P+r"\data\robustness"; os.makedirs(O,exist_ok=True)
w=gdal.Open(S+r"\H8_Watersheds.tif"); a=w.ReadAsArray(); gt=w.GetGeoTransform(); nd=w.GetRasterBand(1).GetNoDataValue()
rr,cc=np.where((a>0)&(a!=nd))
x0=gt[0]+cc.min()*gt[1]; x1=gt[0]+(cc.max()+1)*gt[1]; y1=gt[3]+rr.min()*gt[5]; y0=gt[3]+(rr.max()+1)*gt[5]
res=1/1200
nx=int(np.ceil((x1-x0)/res/24))*24; ny=int(np.ceil((y1-y0)/res/24))*24
bounds=(x0,y1-ny*res,x0+nx*res,y1)
def warp(f,alg="average"):
    d=gdal.Warp("",f,format="MEM",outputBounds=bounds,width=nx,height=ny,dstSRS="EPSG:4326",resampleAlg=alg,dstNodata=-9999)
    b=d.ReadAsArray().astype("f8"); b[b==-9999]=np.nan; return b
C=warp(S+r"\R1_Cfactor.tif"); K=warp(S+r"\R2_Kfactor.tif"); LS=warp(S+r"\R3_LSfactor.tif"); R=warp(P+r"\data\Rain_CHIRPS_Dec2-5_before_wk2.tif","bilinear")
Mw=warp(S+r"\H8_Watersheds.tif","mode"); M=np.isfinite(Mw)&(Mw>0)&(Mw!=nd)
ok=M&np.isfinite(C)&np.isfinite(K)&np.isfinite(LS)&np.isfinite(R)
def blockmean(E,k):
    h,w_=E.shape; e=E.reshape(h//k,k,w_//k,k); v=np.isfinite(e)
    s=np.nansum(e,axis=(1,3)); n=v.sum(axis=(1,3)); return np.where(n>=0.5*k*k,s/np.maximum(n,1),np.nan)
Cm=np.where(ok,C,np.nan); Km=np.where(ok,K,np.nan); LSm=np.where(ok,LS,np.nan); Rm=np.where(ok,R,np.nan)
E0=Rm**1.81*Km*LSm*Cm; Elin=Rm*Km*LSm*Cm
B0=blockmean(E0,12); vb=np.isfinite(B0); H0=B0>=np.nanpercentile(B0,90)
Bl=blockmean(Elin,12); Hl=Bl>=np.nanpercentile(Bl,90)
out={"grid_px":[nx,ny],"valid_90m_px":int(ok.sum()),"blocks_1km":int(vb.sum())}
out["event_vs_linear_R"]={"spearman":float(st.spearmanr(B0[vb],Bl[vb]).correlation),"top10_jaccard":float((H0&Hl).sum()/(H0|Hl).sum())}
rng=np.random.default_rng(42); classes=np.unique(np.round(C[ok],4)); Cr=np.round(C,4)
N=500; hot=np.zeros(B0.shape); rho=[]; jac=[]
by,bx=ny//60+1,nx//60+1
for i in range(N):
    b=rng.uniform(1.0,2.0); Cp=Cm.copy()
    for c,f in zip(classes,rng.uniform(0.5,1.5,len(classes))): Cp[Cr==c]*=f
    kn=np.kron(rng.lognormal(0,0.15,(ny//12,nx//12)),np.ones((12,12)))
    rn=np.kron(rng.lognormal(0,0.2,(by,bx)),np.ones((60,60)))[:ny,:nx]
    cap=rng.choice([np.inf,200,100,50])
    B=blockmean((Rm*rn)**b*(Km*kn)*np.minimum(LSm,cap)*Cp,12); Hh=B>=np.nanpercentile(B,90)
    hot+=Hh; rho.append(st.spearmanr(B0[vb],B[vb]).correlation); jac.append((H0&Hh).sum()/(H0|Hh).sum())
Ph=np.where(vb,hot/N,np.nan); rho=np.array(rho); jac=np.array(jac)
out["monte_carlo"]={"N":N,"spearman_p5_p50_p95":np.percentile(rho,[5,50,95]).round(3).tolist(),"top10_jaccard_p5_p50_p95":np.percentile(jac,[5,50,95]).round(3).tolist(),
 "baseline_top10_cells":int(H0.sum()),"cells_P_ge_0.9":int((Ph>=0.9).sum()),"cells_P_ge_0.5":int((Ph>=0.5).sum()),"baseline_top10_with_P_ge_0.5":int((H0&(Ph>=0.5)).sum())}
# Gi* at three scales
def gistar(B):
    v=np.isfinite(B); x=np.where(v,B,0); n=v.sum(); xb=x[v].mean(); s=np.sqrt((x[v]**2).mean()-xb**2)
    p=np.pad(x,1); pv=np.pad(v.astype(float),1); h,w_=B.shape
    S1=sum(p[1+dy:1+dy+h,1+dx:1+dx+w_] for dy in(-1,0,1) for dx in(-1,0,1))
    W=sum(pv[1+dy:1+dy+h,1+dx:1+dx+w_] for dy in(-1,0,1) for dx in(-1,0,1))
    z=(S1-xb*W)/(s*np.sqrt((n*W-W**2)/(n-1))); return np.where(v,z,np.nan)
lon0=bounds[0]; maup={}; Z={}
for k,lab in ((6,"0.5km"),(12,"1km"),(24,"2km")):
    z=gistar(blockmean(E0,k)); Z[lab]=(z,k); hs=z>=1.645
    cols=np.where(hs)[1]; maup[lab]={"cells":int(np.isfinite(z).sum()),"hot90":int(hs.sum()),"hot99":int((z>=2.576).sum()),"hot_area_km2":float(hs.sum()*(k*90)**2/1e6),"west_edge_lon":float(lon0+cols.min()*k*res) if len(cols) else None}
z1=Z["1km"][0]>=1.645; A1=np.kron(z1,np.ones((12,12)))
for lab in("0.5km","2km"):
    z,k=Z[lab]; Ak=np.kron(z>=1.645,np.ones((k,k)))
    maup[lab]["overlap_with_1km_hot_frac"]=float((A1.astype(bool)&Ak.astype(bool)&ok).sum()/max((A1.astype(bool)&ok).sum(),1))
out["maup_gistar"]=maup
json.dump(out,open(O+r"\robustness_summary.json","w"),indent=1)
def save(arr,k,name):
    d=gdal.GetDriverByName("GTiff").Create(O+"\\"+name,arr.shape[1],arr.shape[0],1,gdal.GDT_Float32,options=["COMPRESS=DEFLATE"])
    d.SetGeoTransform((bounds[0],res*k,0,bounds[3],0,-res*k)); d.SetProjection('GEOGCS["WGS 84",DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433],AUTHORITY["EPSG","4326"]]')
    b=d.GetRasterBand(1); b.SetNoDataValue(-9999); b.WriteArray(np.where(np.isfinite(arr),arr,-9999)); d=None
save(Ph,12,"MC_P_hotspot_1km.tif"); save(E0,1,"E_event_90m.tif")
for lab,(z,k) in Z.items(): save(z,k,f"Gi_{lab}.tif")
print(json.dumps(out))
