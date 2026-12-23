from sintesi import *
f=open('EXP091_092.md','w')
def line(s):print(s,file=f)
line("""# EXP-091 e EXP-092 | 23 dicembre 2026

## EXP-091 · Quanto costa ridurre la correlazione residua?

Medie sui tre scenari. Griglia completa e alternata con EWMA. C indica H costante. Le potenze sono espresse in percentuale contro C. Δ misura la variazione sui concordi in punti percentuali passando dalla griglia completa all’alternata. IC puntuali bootstrap appaiati al 95%.

| ρ | Media moduli C completa | Alternata | Potenza + completa | Alternata | Δ [IC] | Potenza − completa | Alternata |
|---|---:|---:|---:|---:|---:|---:|---:|""")
t=pd.read_csv(out/'EXP091_sintesi.csv');d=pd.read_csv(out/'EXP091_differenze.csv')
for r in grid:
 a,b=t[(t.rho==str(r))&(t.scenario=='media')&t.metodo.str.endswith('_EWMA')].itertuples()
 z=d[(d.rho==str(r))&(d.scenario=='media')&(d.A=='split_EWMA')&(d.B=='Whittle_EWMA')&(d.metrica=='P_C_pos')].iloc[0]
 line(f'|{r:.2f}|{a.abs_C:.3f}|{b.abs_C:.3f}|{100*a.P_C_pos:.1f}|{100*b.P_C_pos:.1f}|{100*z.A_meno_B:+.1f} [{100*z.low:.1f}, {100*z.high:.1f}]|{100*a.P_C_neg:.1f}|{100*b.P_C_neg:.1f}|')
line("""
Con ρ fino a 0,50 la perdita di potenza positiva osservata è fra 4,7 e 8,3 punti. In queste celle anche i falsi positivi superiori differiscono, 8,3–11,0% sulla completa e 2,7–3,7% sull’alternata. Non si può attribuire tutta la differenza alla sola efficienza. Ai due ρ elevati i falsi positivi superiori coincidono fra metodi per ciascun ρ. La potenza positiva è vicina nelle stime puntuali, ma gli intervalli sono ampi. Non è dimostrata equivalenza. Per i discordi il costo è invece marcato anche a ρ elevato.

## EXP-092 · Confronto a parità di preprocessing

Medie a ρ 0,90 e 0,99 sui tre scenari. I indica H indipendenti. FP e potenze in percentuale contro C.

| Metodo | Media moduli C | Media moduli I | FP+ | Potenza + | FP− | Potenza − |
|---|---:|---:|---:|---:|---:|---:|""")
t=pd.read_csv(out/'EXP092_sintesi.csv')
for x in t[(t.rho=='media')&(t.scenario=='media')].itertuples():
 line(f'|{x.metodo}|{x.abs_C:.3f}|{x.abs_I:.3f}|{100*x.FP_C_pos:.1f}|{100*x.P_C_pos:.1f}|{100*x.FP_C_neg:.1f}|{100*x.P_C_neg:.1f}|')
line("""
Il variogramma normalizzato supera l’alternato normalizzato sui concordi di 13,2 punti (IC puntuale da 1,2 a 26,3). Conserva tuttavia una forte correlazione residua. Il minimo della media dei moduli sotto entrambi i nulli è dell’alternato normalizzato. Rispetto alla griglia completa normalizzata, il suo vantaggio in potenza positiva è appena 0,7 punti (IC da −12,8 a +18,7).

Per il manoscritto, presentare la riduzione della correlazione fra stime come contributo principale. Distinguere il rilevamento dei concordi da quello dei discordi. Una soglia calibrata sullo scenario può dare buona potenza anche con elevata correlazione sotto il nullo.

## Riproducibilità

199 basi per cella, 99 di calibrazione e 100 di test. Le 6 celle ad alto ρ sono condivise dai due esperimenti. I 4.776 checkpoint corrispondono a 3.582 pannelli distinti per combinazione di indice, scenario e ρ. I risultati storici di EXP-086 sono riusati sulle stesse basi. Verificati 576 e 768 tassi di rigetto e l’identità delle righe in comune. Vedere LEGGIMI.md per metodi, esclusioni e limiti. Nessuna modifica al manoscritto v11.""")
