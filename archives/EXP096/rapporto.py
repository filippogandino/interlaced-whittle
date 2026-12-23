import pandas as pd
a=pd.read_csv('curve.csv')
s=pd.read_csv('soglie.csv')
methods=['Whittle_EWMA','split_EWMA','VAR_EWMA']
names=['Whittle completo','Whittle alternato','Variogramma']
print("""# EXP-096 · Intensità delle variazioni di H e potenza

23 dicembre 2026 · Analisi successiva alla v12

**La direzione delle variazioni conta soprattutto per effetti piccoli.** Con ρ pari a 0,90 e 0,99 e Δ = 0,005, per i discordi il variogramma supera Whittle alternato di 87,58 punti percentuali (IC puntuale 95% da 84,02 a 91,14). Whittle completo lo supera di 66,32 punti (da 62,30 a 70,35). Per i concordi i tre metodi rimangono sotto l’8% in questa stessa media. I confronti utilizzano EWMA per tutti e tre gli stimatori.

Quando gli errori sono fortemente correlati sotto il nullo, una diminuzione della correlazione può risultare facile da rilevare con la soglia inferiore specifica del modello. Questo è compatibile con l’asimmetria osservata. EXP-095 mostra che un ritardo imprevisto può produrre falsi positivi proprio in questa coda. La potenza qui riportata presuppone che la calibrazione sia adeguata allo scenario.

## Soglia di potenza dell’80%

I due stati sono H = 0,5 ± Δ. La distanza fra gli stati è 2Δ. Si calcola prima la potenza media equiponderata fra celle e poi il primo attraversamento. Ogni voce riporta il primo Δ provato che raggiunge l’80%, seguito tra parentesi dalla stima lineare fra punti adiacenti. Le interpolazioni descrivono la curva osservata e non sono limiti di confidenza. Per il variogramma sui discordi a ρ elevato la soglia è già superata al primo punto positivo. La relativa interpolazione usa il 5% a Δ = 0 ed è particolarmente incerta.

| Gruppo | Metodo | Concordi | Discordi |
|---|---|---:|---:|""")
for r,lab in [('media','Tutti'),('alta','ρ elevato')]:
 for m,name in zip(methods,names):
  z=s[(s.rho==r)&(s.scenario=='media')&(s.metodo==m)]
  print('|'+lab+'|'+name+'|'+''.join(f'{v.prima_80:.3f} ({v.interpolata:.4f})|'.replace('.',',') for v in z.itertuples()))
for r,lab in [('media','sei valori di ρ'),('alta','ρ = 0,90 e 0,99')]:
 print(f'\n## Potenza percentuale · {lab}\n')
 print('F indica Whittle completo, A Whittle alternato, V variogramma. Il segno + indica concordanza e il segno − discordanza.\n')
 print('| Δ | F + | A + | V + | F − | A − | V − |\n|---|---:|---:|---:|---:|---:|---:|')
 for de,g in a[(a.rho==r)&(a.scenario=='media')].groupby('delta'):
  print((f'|{de:.3f}|'+''.join(f'{100*g[(g.alternativa==t)&(g.metodo==m)].potenza.item():.2f}|' for t in ['concorde','discorde'] for m in methods)).replace('.',','))
print("""
## Collegamento con la Tabella III della v12

La tabella originale usa soltanto i due ρ elevati e una singola ripartizione. Il punto Δ = 0,02 riproduce la rianalisi integrata di EXP-097 per questi due valori. La media su tutti i ρ risponde a una domanda diversa. A Δ = 0,02 sui concordi nella media generale, la differenza fra Whittle completo e alternato è 0,54 punti (IC puntuale da −3,39 a 4,48). Il variogramma supera l’alternato di 7,90 punti (da 3,51 a 12,29). Il primo intervallo comprende zero e non dimostra equivalenza.

## Protocollo

Sei correlazioni delle innovazioni (0, 0,25, 0,50, 0,75, 0,90 e 0,99) e tre scenari (gaussiano, volatilità lognormale comune, volatilità con salti comuni). Si conserva il disegno di EXP-091, con 199 indici di replica indipendenti, ciascuno con 48 segmenti indipendenti, 1024 campioni iniziali e 9999 utili. Stessi numeri casuali fra ampiezze, metodi e celle. Rumore gaussiano frazionario per immersione circolante, AR di modulo 0,10 con inversione di segno in metà dei segmenti. EWMA causale sui quadrati con guadagno 0,04. Whittle sui bin 5–2000, variogramma sul profilo cumulato ai ritardi 2, 4, 8, 16, 32 e 64.

Il nullo C fissa H = 0,50. Per ciascuna cella e metodo il test superiore sui concordi e quello inferiore sui discordi sono separati. Si integrano tutte le ripartizioni 99/100. Escludendo l’indice di test, se K tra i 198 punteggi nulli sono almeno altrettanto estremi, la probabilità di rigetto è la probabilità ipergeometrica di selezionarne al massimo quattro su 99. Il 5% per coda a Δ = 0 deriva dai ranghi senza pareggi. Le ripartizioni non aggiungono repliche indipendenti. Intervalli normali approssimati mediante jackknife appaiato per indice, con ricalibrazione, senza correzioni multiple. Cautela presso la saturazione. Non si può estendere la soglia a scenari ignoti senza validazione.

## Verifiche e riproduzione

75.222 righe di punteggi. Scarto massimo inferiore a 2,8 × 10⁻⁹ rispetto ai punteggi di riferimento a Δ = 0,02. Secondo calcolo combinatorio su 756 stime elementari di potenza e controllo di 84 valori comuni a EXP-093 e EXP-097.

Da Linux con Python 3, NumPy, pandas, SciPy e Matplotlib, nella cartella estratta:

    python3 analisi.py --csv
    python3 verifica.py
    python3 grafico.py
    python3 rapporto.py

Per rigenerare anche le simulazioni eseguire python3 simula.py --workers 6 e poi python3 analisi.py senza --csv. I checkpoint si riusano automaticamente a parità di codice. Il comando senza --csv sovrascrive repliche.csv. Per una prova breve usare --n 2 con simula.py. L’analisi completa richiede 199 repliche.

curve.csv contiene proporzioni, errori standard e intervalli puntuali. soglie.csv riporta gli estremi della griglia, l’interpolazione e un indicatore di non monotonia. confronti.csv riporta metodo indicato meno Whittle alternato. In repliche.csv la colonna indipendente è il punteggio accessorio per etichette bilanciate, escluso dalla calibrazione C. I file riferimento.csv, ref93.csv e ref97.csv contengono i controlli storici. La voce alta indica la media a ρ = 0,90 e 0,99.""")
