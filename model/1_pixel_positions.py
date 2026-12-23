# recover pixel positions from outline + row-major order
import pandas as pd,numpy as np,json,shapely
from shapely.geometry import shape
from shapely.ops import transform
from pyproj import Transformer
p=pd.read_csv('../data/model_input/pixels.csv.gz');s=pd.read_csv('../data/model_input/sites.csv').set_index('id')
G={int(f['properties']['id']):shape(f['geometry']) for f in json.load(open('../data/part3_outlines_final.geojson'))['features']}
res=[];ok=0
for i,q in p.groupby('id'):
    lon=s.lon[i];z0=int((lon+180)//6)+1;hit=None
    for z in (z0,z0-1,z0+1):
        P=transform(Transformer.from_crs(4326,32600+z,always_xy=True).transform,G[i]);b=P.bounds
        for ox in (0,15,5,10,20,25):
            for oy in (0,15,5,10,20,25):
                x=np.arange(np.floor(b[0]/30)*30-30+ox,b[2]+31,30);y=np.arange(np.ceil(b[3]/30)*30+30+oy,b[1]-61,-30)
                X,Y=np.meshgrid(x,y);m=shapely.contains_xy(P,X,Y)
                if m.sum()!=len(q): continue
                e=shapely.distance(P.boundary,shapely.points(X[m],Y[m]));er=np.abs(e-q.edge.to_numpy()).max()
                if er<.6: hit=(z,ox,oy,X[m],Y[m],er);break
            if hit:break
        if hit:break
    if hit: ok+=1;res.append(q.assign(x=hit[3],y=hit[4]))
    else: print('miss',i,len(q))
print(ok,p.id.nunique());pd.concat(res).to_csv('pix_xy.csv',index=False)
