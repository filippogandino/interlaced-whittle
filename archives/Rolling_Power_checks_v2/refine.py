from power import *
if __name__=='__main__':
    cases=[(t,10000,200,10000,100) for t in (280000,300000,320000,340000)]
    cases+=[(t,10000,2000,10000,100) for t in (120000,360000)]
    # For 2000 the half-window is 2.5 steps. Generate at stride 1000 and decimate.
    for j,c in enumerate(cases,16):one((j,c))
