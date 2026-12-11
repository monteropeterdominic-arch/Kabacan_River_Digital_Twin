import numpy as np, json
from osgeo import gdal
P=r"C:\Users\PETER DOMINIC\Documents\Kabacan_River_Twin"; S=P+r"\data\supermap_out"
w=gdal.Open(S+r"\H8_Watersheds.tif"); gt=w.GetGeoTransform()
def onto(f,ref=S+r"\R9_IC_stream.tif"):
    r=gdal.Open(ref); g=r.GetGeoTransform(); W,H=r.RasterXSize,r.RasterYSize
    d=gdal.Warp("",f,format="MEM",outputBounds=(g[0],g[3]+H*g[5],g[0]+W*g[1],g[3]),width=W,height=H,resampleAlg="near" if "H8" in f else "average",dstNodata=-9999)
    a=d.ReadAsArray().astype("f8"); a[a<=-9999]=np.nan; return a,g
out={}
for n in ["R9_IC_stream","R10_SDR_stream","R11_SedYield_stream","R5_RUSLE_EI"]:
    d=gdal.Open(S+"\\"+n+".tif"); b=d.GetRasterBand(1); a=b.ReadAsArray().astype("f8"); nd=b.GetNoDataValue()
    if nd is not None: a[a==nd]=np.nan
    a[~np.isfinite(a)]=np.nan
    out[n]={"px":[d.RasterXSize,d.RasterYSize],"res_deg":d.GetGeoTransform()[1],"nodata":nd,"pct":np.nanpercentile(a,[1,5,25,50,75,95,99]).round(4).tolist(),"valid":int(np.isfinite(a).sum())}
IC,g=onto(S+r"\R9_IC_stream.tif"); SDR,_=onto(S+r"\R10_SDR_stream.tif"); WS,_=onto(S+r"\H8_Watersheds.tif"); E,_=onto(S+r"\R5_RUSLE_EI.tif")
M=np.isfinite(WS)&(WS>0)&(WS<100)&np.isfinite(IC)&np.isfinite(E)
SY=E*SDR
out["in_catchment_px"]=int(M.sum())
out["SDR_in_catch_pct"]=np.nanpercentile(SDR[M],[5,50,95]).round(3).tolist()
out["mean_SDR_weighted_by_E"]=float(np.nansum(SDR[M]*E[M])/np.nansum(E[M]))
# share of delivered sediment from top 10% erosion pixels vs share of gross
t=np.nanpercentile(E[M],90); top=M&(E>=t)
out["top10pct_erosion_px_share_gross"]=float(np.nansum(E[top])/np.nansum(E[M])); out["top10pct_erosion_px_share_delivered"]=float(np.nansum(SY[top])/np.nansum(SY[M]))
# by sub-watershed
for k in np.unique(WS[M]): mk=M&(WS==k); out[f"ws{int(k)}"]={"area_frac":float(mk.sum()/M.sum()),"gross_share":float(np.nansum(E[mk])/np.nansum(E[M])),"delivered_share":float(np.nansum(SY[mk])/np.nansum(SY[M])),"meanSDR":float(np.nanmean(SDR[mk]))}
# east/west of 125.18
lon=g[0]+(np.arange(IC.shape[1])+0.5)*g[1]; east=M&(lon[None,:]>=125.18)
out["east_125.18"]={"area_frac":float(east.sum()/M.sum()),"gross_share":float(np.nansum(E[east])/np.nansum(E[M])),"delivered_share":float(np.nansum(SY[east])/np.nansum(SY[M]))}
# corr IC vs log dist? just IC vs SDR sanity
json.dump(out,open(P+r"\data\robustness\sdr_stream_summary.json","w"),indent=1); print(json.dumps(out))
