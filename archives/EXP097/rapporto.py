import pandas as pd
d=pd.read_csv('risultati.csv')
print("""# EXP-097 · Potenza degli otto stimatori con calibrazione integrata

23 dicembre 2026 · Analisi della Tabella III della v12

Con H costante come nullo, sui concordi il vantaggio del variogramma con EWMA su Whittle alternato con EWMA passa da 13,17 punti nella ripartizione di EXP-092 a 11,28 punti integrando le ripartizioni. L’intervallo jackknife puntuale al 95% è da 2,78 a 19,78 punti. Il vantaggio osservato è positivo nelle sei celle, da 5,72 a 13,73 punti. Sotto il nullo, la media di |r| resta 0,929 per il variogramma e 0,123 per Whittle alternato. Una soglia specifica per lo scenario consente alta potenza anche in presenza di forte correlazione residua.

## Confronti appaiati

Con EWMA e nullo C, l’alternato supera la griglia completa sui concordi di 2,41 punti (IC da −5,98 a 10,80). La stima è incerta. Sui discordi perde 16,19 punti (IC da −21,21 a −11,18). Per l’alternato, aggiungere EWMA aumenta la potenza sui concordi di 15,97 punti (IC da 8,80 a 23,14), mentre sui discordi la variazione è −3,66 punti (IC da −9,24 a 1,92).

## Medie sulle sei celle

Potenze in percentuale. Le colonne 92 usano il singolo split originale e le colonne 97 la calibrazione integrata. Il segno + indica concordanza e il segno − discordanza. La media del modulo della correlazione sotto il nullo usa tutte le basi e resta invariata. Le medie arrotondate a 100% non garantiscono rilevazione perfetta su nuovi dati.""")
for n,title in [('C','H costante'),('B','H variabile con quattro coppie bilanciate')]:
 print(f'\n### Nullo {n} · {title}\n')
 print('| Metodo | EWMA | Media moduli | 92 + | 97 + | 92 − | 97 − |\n|---|---|---:|---:|---:|---:|---:|')
 t=d[(d.rho=='media')&(d.scenario=='media')&(d.nullo==n)]
 for m,name in zip(['Whittle','split','LW250','wavelet_log','wavelet_Whittle','DFA','VAR','DMA2'],['Whittle completo','Whittle alternato','Local Whittle 250','Wavelet log','Wavelet Whittle','DFA','Variogramma','Media mobile']):
  for suffix in ['','_EWMA']:
   a,b=t[t.metodo==m+suffix].itertuples()
   print('|'+name+'|'+('Sì' if suffix else 'No')+('|%.3f|%.2f|%.2f|%.2f|%.2f|'%(getattr(a,'abs_'+n),100*a.P92,100*a.P97,100*b.P92,100*b.P97)).replace('.',','))
print("""
## Disegno e limiti

Pannelli di EXP-092, con correlazioni delle innovazioni 0,90 e 0,99 e tre scenari equiponderati, gaussiano, volatilità comune, volatilità con salti comuni. Ogni cella contiene 199 pannelli da 48 segmenti. EWMA causale con guadagno 0,04. Il nullo principale C fissa H a 0,50. L’analisi secondaria B bilancia esattamente le quattro coppie ordinate dei valori 0,48 e 0,52. B non equivale a permutare indipendentemente i profili. Le due alternative assegnano stati concordi o discordi.

Si usa una calibrazione distinta per metodo, preprocessing, scenario, ρ, nullo e coda. Per ogni pannello di test si esclude dalla calibrazione il nullo con lo stesso indice. Fra i 198 candidati, K punteggi sono almeno altrettanto estremi nella direzione del test. La probabilità di rigetto mediata sulle scelte di 99 pannelli è P(X ≤ 4) con X ipergeometrica di parametri 198, K e 99. La media sui 199 indici integra tutte le ripartizioni 99/100. Senza pareggi il 5% medio per singola coda è un’identità di rango. Non vale come garanzia per soglie trasferite o per le due code combinate.

Il jackknife elimina lo stesso indice in tutte le celle e ricalcola la calibrazione con 197 candidati. Intervalli normali approssimati puntuali al 95%, senza correzione multipla, da interpretare con cautela presso la saturazione. Si riutilizzano le stesse simulazioni, senza nuove repliche indipendenti. Il confronto verifica la sensibilità alla ripartizione. Per il trasferimento fra scenari si veda EXP-094.

## Riproduzione

Eseguire python3 analisi.py, python3 verifica.py e python3 rapporto.py con NumPy, pandas e SciPy. pannelli.csv e confronto92.csv provengono da EXP091_092.zip, confronto93.csv da EXP093.zip. Il controllo combinatorio verifica 384 potenze e 384 falsi positivi per ciascun disegno e riproduce le 24 potenze condivise con EXP-093.

risultati.csv riporta proporzioni e medie per metodo, con variazione pari a P97 meno P92. differenze.csv riporta A meno B tra stimatori nella calibrazione integrata, con errore standard e limiti in proporzioni. VAR indica il variogramma, split la griglia alternata e DMA2 la media mobile. La voce media assegna peso uguale alle celle.""")
