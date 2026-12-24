"""Étape SIG facultative. Croise les pixels du masque agricole avec HydroBASINS Afrique v1c."""
import sys, zipfile,io,json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import shapefile, shapely
from shapely.geometry import shape

from pyproj import Transformer
import rasterio
from rasterio.features import rasterize
from base import S,D,save,read
SOURCE='https://data.hydrosheds.org/file/hydrobasins/standard/hybas_af_lev01-12_v1c.zip'
SHA='6b331a6e89d56c3a542dcee39a7e6e8700d0cf7c94083c5946c7db0d262a48d6'

def pixels():
    f=json.loads((S/'territoires_67.geojson').read_text(encoding='utf8'))['features']
    ids=list(read('W_67.csv',index_col=0).index)
    geos={item['properties']['id_prov']:shape(item['geometry']) for item in f}
    assert set(ids)==set(geos) and len(ids)==67
    rows=[]
    for file in sorted(S.glob('cultures_h*.tif')):
        with rasterio.open(file) as ds:
            trans=Transformer.from_crs(4326,ds.crs,always_xy=True)
            inv=Transformer.from_crs(ds.crs,4326,always_xy=True)
            lab=rasterize(((shapely.transform(geos[u],trans.transform,interleaved=False),i+1) for i,u in enumerate(ids)),
                    out_shape=ds.shape,transform=ds.transform,dtype='uint8')
            z=ds.read(1)
            i,j=np.where((lab>0)&(z!=ds.nodata)&(z>=500))
            x,y=ds.transform*(j+.5,i+.5)
            lon,lat=inv.transform(x,y)
            a=ds.res[0]*ds.res[1]/1e6
            rows.append(pd.DataFrame(dict(i=lab[i,j]-1,lon=lon,lat=lat,km2=z[i,j].astype(float)*a/1000)))
    pix=pd.concat(rows,ignore_index=True)
    mask=read('masque.csv').set_index('id_prov').loc[ids]
    check=pix.groupby('i').km2.agg(['sum','size'])
    print('Pixels admissibles',len(pix),'surface agricole',pix.km2.sum(),'km²',flush=True)
    print('Écarts de comptage par rapport au masque de référence', (check['size'].values-mask.nb_pixels).loc[lambda x:x!=0].to_dict())
    assert np.array_equal(check['size'],mask.nb_pixels)
    # GeoTIFF à fraction tronquée au millième. Borne d'erreur par pixel, comptage exact.
    delta=mask.km2_masque.values-check['sum'].values
    assert (delta>=-1.e-6).all() and (delta<=mask.nb_pixels.values*a/1000+1.e-6).all()
    print('Écart maximal relatif de surface',max(delta/mask.km2_masque.values))
    return pix,ids

def overlay(archive,pix,ids,level,folder):
    name=f'hybas_af_lev{level:02}_v1c'
    reader=shapefile.Reader(**{k:io.BytesIO(archive.read(name+'.'+k)) for k in ('shp','dbf','shx')})
    attrs={int(r.HYBAS_ID):(int(r.NEXT_DOWN),int(r.NEXT_SINK),int(r.ENDO),int(r.COAST)) for r in reader.iterRecords()}
    bbox=[pix.lon.min()-.01,pix.lat.min()-.01,pix.lon.max()+.01,pix.lat.max()+.01]
    # Assigner par le centre de cellule dans le repère géographique de la couche.
    polys={}
    for sr in reader.iterShapeRecords(bbox=bbox):
        geom=shape(sr.shape.__geo_interface__)
        if not geom.is_valid:geom=shapely.make_valid(geom)
        polys[int(sr.record.HYBAS_ID)]=geom
    indices=sorted(polys)
    geometries=np.array([polys[i] for i in indices],dtype=object)
    shapely.prepare(geometries)
    tree=shapely.STRtree(geometries)
    labels=np.full(len(pix),-1,dtype=int)
    ndup=0
    for start in range(0,len(pix),50000):
        b=pix.iloc[start:start+50000]
        ii,jj=tree.query(shapely.points(b.lon,b.lat))
        hit=shapely.intersects_xy(geometries[jj],b.lon.values[ii],b.lat.values[ii])
        ii,jj=ii[hit],jj[hit]
        ndup+=len(ii)-len(np.unique(ii))
        # Sur une frontière exacte, conserver l'identifiant le plus petit.
        dest=labels[start:start+len(b)]
        dest[:]=len(indices)
        np.minimum.at(dest,ii,jj)
        dest[dest==len(indices)]=-1
    pix=pix.copy()
    pix['sub']=np.r_[np.array(indices,dtype=np.int64),0][labels]
    sub=sorted(set(pix['sub'])-{0})
    print('Niveau',level,'non attribués',sum(labels<0),'multiples',ndup,'sous-bassins',len(sub),flush=True)
    table=pix.groupby(['i','sub']).km2.agg(['size','sum']).reset_index()
    table.columns=['i','sous_bassin','pixels','km2_agri']
    table['id_prov']=[ids[i] for i in table.i]
    table['exutoire']=[attrs[n][1] if n else 0 for n in table.sous_bassin]
    table['cotier_groupe']=[attrs[n][3] if n else 0 for n in table.sous_bassin]
    table['part_province']=table.km2_agri/table.groupby('i').km2_agri.transform('sum')
    save(table.drop(columns='i'),f'surfaces_N{level}.csv',folder)
    # Accessibilité aval stricte. Arrêt avant une liaison virtuelle endoréique.
    links=[]
    for a in sub:
        sink=attrs[a][1]
        b=a
        path={b}
        while b!=sink and attrs[b][2]!=2 and attrs[b][0]>0:
            c=attrs[b][0]
            assert c not in path
            if attrs[c][1]!=sink:break
            path.add(c)
            if c in sub and not attrs[a][3] and not attrs[c][3]:
                links.append([a,c,len(path)-1])
            b=c
        assert b==sink, (a,b,sink)
    save(pd.DataFrame(links,columns=['amont','aval','nombre_pas']),f'connexions_N{level}.csv',folder)
    print('Connexions amont-aval entre sous-bassins agricoles',len(links),flush=True)
def main(src,dest):
    with open(src,'rb') as f:
        assert hashlib.file_digest(f,'sha256').hexdigest()==SHA
    pix,ids=pixels()
    dest.mkdir(exist_ok=True,parents=True)
    with zipfile.ZipFile(src) as z:
        for lev in (8,6):overlay(z,pix,ids,lev,dest)
if __name__=='__main__':
    if len(sys.argv)<2:raise SystemExit('Fournir en argument le ZIP HydroBASINS Afrique v1c disponible sur '+SOURCE)
    main(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else D/'recalcul_SIG')
