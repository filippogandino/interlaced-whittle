"""Generate or check the two panel tables from the supplied aggregate results."""
from pathlib import Path
import pandas as pd,sys
def load(i):
 t=pd.read_csv(f'experiments/risultati/EXP0{i}_sintesi.csv')
 return t[t.scenario=='media'].set_index(['rho','metodo'])
def row(name,values):
 return name+' & '+' & '.join(f'{v:.3f}'.removeprefix('0') for v in values)+r'\\'
def save(name,lines):
 p=Path('sections/09b_benchmarks.tex')
 old=p.read_text().split('% start '+name+'\n')[1].split('% end '+name)[0]
 txt='\n'.join(lines)+'\n'
 if '--write' in sys.argv:p.write_text(p.read_text().replace(old,txt))
 else:assert old==txt,p
a=load(92)
lines=[]
for suffix in ['','_EWMA']:
 lines.append(r'\multicolumn{7}{@{}l}{\emph{'+('Causal EWMA' if suffix else 'Raw returns')+r'}}\\')
 for m,n in zip(['Whittle','split','LW250','wavelet_log','wavelet_Whittle','DFA','VAR','DMA2'],['Full Whittle','Interlaced Whittle','Local Whittle','Wavelet log','Wavelet Whittle','Linear DFA','Variogram','Moving average']):
  v=a.loc['media',m+suffix]
  lines.append(row(n,[v.abs_C,v.abs_I,v.FP_C_pos,v.P_C_pos,v.FP_C_neg,v.P_C_neg]))
 if not suffix:lines.append(r'\midrule')
save('panel_methods',lines)
b=load(91)
lines=[]
for r in [0.,.25,.5,.75,.9,.99]:
 v=[b.loc[str(r),m+'_EWMA'] for m in ['Whittle','split']]
 lines.append(row(f'{r:.2f}',[x[k] for k in ['abs_C','FP_C_pos','P_C_pos','P_C_neg'] for x in v]))
save('panel_rho',lines)
print('Verified 16 method rows and 6 correlation rows.')
