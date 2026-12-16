import pandas as pd
import numpy as np
from compare import (LLH, XYZ, POL, ENU, MAP, compare, summary, ITB, G,
                     calculate, xyz, polar, project)
from geo import SLIDE, bowring

cases = []


def test(name,points,fields,labels,m,**opts):
    opts.update(m=m)
    df,errors = compare(points,fields,labels,opts)
    assert not errors,errors
    cases.append(df.assign(Modul=name,Konfigurasi=str(opts)))
    print(name,df['Δ'].abs().max())


if __name__=='__main__':
    coords = [SLIDE,xyz(*G),xyz(0,0,0)]
    test('Bowring',coords,XYZ,LLH,0,rev=True)
    test('Geodetik',[G,bowring(*SLIDE)],LLH,XYZ,0)
    test('Polar',coords,XYZ,POL,1,rev=True)
    test('Polar maju',[polar(*p) for p in coords],POL,XYZ,1)
    test('ENU',[xyz(*G),SLIDE],XYZ,ENU,2,origin=G)
    test('ENU balik',[(0,0,0),(10,20,30)],ENU,XYZ,2,origin=G,rev=True)
    for mb in [False,True]:
        opts = dict(mb=mb,pivot=ITB,frame=True)
        name = 'Molodensky-Badekas' if mb else 'Bursa-Wolf'
        test(name,[ITB,SLIDE],XYZ,XYZ,3,**opts)
        v = calculate(SLIDE,3,**opts)[0]
        test(name+' balik',[v],XYZ,XYZ,3,rev=True,**opts)
        np.testing.assert_allclose(calculate(v,3,rev=True,**opts)[0],SLIDE,rtol=0,atol=1e-7)
    for z in ['49S','49.2']:
        test(z,[G],LLH,MAP,4,dst=z)
        test(z+' balik',[project(G,z)],MAP,LLH,4,src=z)
    for s,d,l in [('49S','50S',113.99),('50S','49S',114.01),
                  ('49.2','49.1',111.01),('49.1','49.2',110.99),('49S','49.2',112.79),('49.2','49S',112.79)]:
        points = [project((-7.2,l,42),s)]
        test(s+' ke '+d,points,MAP,MAP,4,src=s,dst=d)
        if len(s)==len(d):
            test('Gotthard '+s,points,MAP,MAP,4,src=s,dst=d,local=True)
    result = pd.concat(cases,ignore_index=True)
    result.to_csv('validasi.csv',index=False,encoding='utf-8-sig')
    pd.concat([summary(d).assign(Modul=k) for k,d in result.groupby('Modul')]).to_csv(
        'ringkasan.csv',index=False,encoding='utf-8-sig')
    assert result['Δ'].abs().max()<.001
    for point in coords:
        np.testing.assert_allclose(xyz(*bowring(*point)),point,atol=1e-7,rtol=0)
