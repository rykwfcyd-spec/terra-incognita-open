from decimal import Decimal as D
from pathlib import Path
import csv
import numpy as np
from contrast import compare, BASE, LAG

ROOT = Path(__file__).resolve().parent
SITES = ['9063085','9063079','9063063','9063053','9063028','9063020']


def main():
    wave = np.zeros((17*240,6))
    levels = np.load(ROOT/'controls.npz')['Y']
    port, coast, increments, predictions = [], [], [], []
    with (ROOT/'response.csv').open() as f:
        for row in csv.DictReader(f):
            i = SITES.index(row['station'])
            j = BASE+(int(row['pass'])-1)*LAG+int(row['minutes'])//6
            y,h = D(row['level_mm']),D(row['signal_mm'])
            assert levels[j,i] == int(y)
            wave[j,i] = float(h)
            coast.append(abs(h))
            b = y-h/2
            assert round(b)==round(b+h)==y
            if i in (0,5):
                port.append(abs(h))
                assert round(y-h)==round(y+h)==y
                if row['phase']=='base':
                    start,signal = y,h
                if row['phase']=='first':
                    increments.append(int(y-start))
                    predictions.append(h-signal)
    assert increments==[-1,-1,-4,8]
    assert [int(x>0) for x in predictions]==[0,1,1,0]
    assert len(port)==104 and len(coast)==305
    assert max(port)==D('0.41036282') and max(coast)==D('0.5272688')
    print(increments,predictions,len(port),max(port),len(coast),max(coast))
    compare(wave)


if __name__=='__main__':
    main()
