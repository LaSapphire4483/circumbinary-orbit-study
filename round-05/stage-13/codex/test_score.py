"""Tests on pre-existing Stage 12 data and synthetic arrays, never on the main jobs."""
from pathlib import Path
import os,tempfile,shutil
import numpy as np
from score import (root,ns,rows,score_path,build,loadlib,gap,first_above,list_transitions,compare,within,origin,H)
def unit():
    assert gap(-1,-1,1500)=='both_censored'
    assert gap(-1,1477,1500)=='>23' and gap(1477,-1,1500)=='<-23'
    assert gap(1499,1498,1498)=='>0' and gap(1498,1499,1499)==-1
    assert first_above(np.array([0.,-1,1,-1.01]),1)==1304
    assert first_above(np.array([0.,-90,90]),90)==-1
    assert list_transitions(np.array([0.,180.,180.5,180.,-180.1,-180.2,0.,185.]))==('1302 1304 1307','1303 1306')
    print('strict, signed, return, re-entry, common-cutoff and censoring rules passed')
def known():
    orig=Path.cwd()
    with tempfile.TemporaryDirectory() as wd:
        try:
            os.chdir(wd);Path('data').mkdir();shutil.copytree(orig/'src','src',ignore=shutil.ignore_patterns('*.so'))
            build('flow');lib=loadlib('flow')
            for n in ns:
                readouts=[];R={};P={};S={}
                for add in 'PK':
                    old=np.load(root/'data'/f'{add}_{n}.npz')
                    seed='C'+add;name=f'{seed}_{add}_{n}'
                    np.savez(Path('data')/(name+'.npz'),state=old['state'][1:,:,0],dense=old['dense'][1:,:,:,0],records=old['records'][1:],back=old['back'][1:],n=n,seed=seed,addition=add,stop=1500,timeout=False)
                    rec,table,q,rep=score_path(n,seed,add,lib)
                    R[name],P[name],S[name]=rec,table,q
                    assert rep['edge_bits'] and rep['dense_bits'] and rep['telemetry_bits']
                    assert rec['T']==rec['med']==rec['pers']==rec['v_T'] and rec['sign']==-1 and not rec['back']
                    readouts.append(rec['T'])
                assert readouts==([1423,1423] if n==96000 else [1424,1423])
                con,df=compare(*R.keys(),R,P,S)
                assert con['over1']==1399 and con['over10']==(1430 if n==96000 else 1409)
                assert con['status']==('exact' if n==96000 else 'one_edge')
                print('Stage 12 archive readback',n,'4 clocks',readouts,'terminal',len(df),'observed rows')
        finally:os.chdir(orig)
if __name__=='__main__':unit();known()
