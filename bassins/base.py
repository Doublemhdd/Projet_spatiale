"""Lecture et écriture des tables de la comparaison hydrographique."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import calendar, hashlib

R=Path(__file__).resolve().parent
S=R/'sources'
D=R/'donnees'
O=R/'resultats'
KEY=['id_prov','annee']
J=[65,81,97,113]
def read(f,**kw):
    return pd.read_csv(S/f,float_precision='round_trip',**kw)
def save(df,f,folder=O):
    folder.mkdir(exist_ok=True)
    df.to_csv(folder/f,index=False,float_format='%.13g',encoding='utf-8',lineterminator='\n')
