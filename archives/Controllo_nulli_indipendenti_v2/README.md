# Memoria indipendente e calibrazione del test di concordanza

**Scopo.** Si confronta la soglia calibrata con memoria costante con una soglia di sensibilità che copre anche due modelli con variazioni indipendenti di H. Il test è unilaterale superiore al 5%. Gli stimatori Whittle, le finestre, il passo e la normalizzazione restano invariati. Gli esperimenti sono sintetici.

## Dati e disegno

Sono incluse 399 repliche per durata e scenario. Le durate sono 360.000, 600.000 e 960.000 osservazioni. I dati a 360.000 provengono dal controllo precedente. I due nuovi esperimenti ricalcolano anche i casi a memoria costante e concorde per verificare l'abbinamento con la simulazione originale. Le nuove durate condividono il seme per indice ma non sono troncamenti della stessa traiettoria.

Lo scenario gauss comprende un coefficiente AR comune che alterna +0,1 e −0,1 ogni 15.000 campioni, con segno e fase iniziali casuali. vol aggiunge volatilità lognormale comune, salti aggiunge anche salti comuni. Correlazione delle innovazioni 0,99. Si scartano 1.024 campioni iniziali. Si usa EWMA causale con guadagno 0,04, una finestra di 9.999 rendimenti, passo 2.000 e frequenze 5–2.000 divise in pari e dispari. Si mediano le due correlazioni incrociate. Gli scenari condividono numeri casuali e gli indici sono l'unità del jackknife. Il campionamento dei salti precede la scelta della fase AR.

Le quattro colonne in out/nulls_T.csv si riferiscono alla stessa replica e allo stesso scenario.

- null (C) indica H costante a 0,5.
- independent (I) indica una permutazione bilanciata indipendente per ciascun canale dei blocchi da 10.000 con H 0,48 oppure 0,52. I confini dei blocchi sono comuni.
- stagger (S) trasla circolarmente il secondo profilo di I di 5.000 osservazioni, con mezzi blocchi agli estremi.
- alt indica un profilo variabile identico per i due canali.

L'indipendenza riguarda i profili casuali. La correlazione empirica dei due profili indipendenti non è forzata a zero. La dipendenza delle innovazioni e i disturbi comuni rimangono.

## Lettura dei risultati

- out/overview.csv riassume i tassi di rifiuto per calibrazione C e max. out/rates.csv contiene tutte le combinazioni di calibrazione e caso da valutare. Le probabilità sono frazioni fra 0 e 1. Con pandas leggere con keep_default_na=False per preservare la stringa null.
- La colonna rule seleziona la calibrazione. max usa il massimo delle tre soglie calcolate sugli stessi 199 indici nello stesso scenario. target indica il caso valutato. Per alt il tasso è la potenza, negli altri casi è la frequenza di falsi positivi. mean è la media equiponderata dei tre scenari.
- cutoff e fixed si riferiscono alla prima partizione 199+200. La soglia è il 190° valore in ordine crescente fra i 199. Si rifiuta con disuguaglianza stretta. La media tra scenari non ha una soglia comune.
- integrated media su ogni possibile insieme di 199 indici di calibrazione escluso l'indice valutato. Per una soglia si usa la distribuzione ipergeometrica. Per max si raggruppano i 398 indici residui nelle otto classi di superamento delle tre soglie rispetto al valore da testare. Il conteggio esatto delle selezioni ammissibili richiede al massimo 9 superamenti per ciascun modello. La ricorrenza è valutata in doppia precisione. Gli errori di simulazione fra traiettorie rimangono.
- jk_se è l'errore standard jackknife eliminando lo stesso indice in tutti gli scenari. lo e hi sono estremi puntuali al 95% su scala logit, poi riportati in probabilità. lower8 è il limite inferiore simultaneo approssimato al 95% per la potenza con max, corretto con Bonferroni sugli otto confronti delle due nuove durate. upper16 riporta un controllo superiore analogo, in una famiglia separata, per il trasferimento C verso I e S. diff_vs_constant e se_diff indicano differenza e incertezza appaiata rispetto alla regola C.
- out/changes.csv confronta le durate. out/replay_all.csv verifica le correlazioni costanti e concordi rispetto ai dati in inputs. out/split_check.csv confronta la media esatta con 20.000 suddivisioni casuali. La variabilità tra suddivisioni non è l'incertezza statistica tra serie indipendenti.
- Con una calibrazione abbinata e statistiche continue, la media al 5% sotto lo stesso modello segue dallo scambio dei ranghi. Per max, il rifiuto è un sottoinsieme del rifiuto con la soglia abbinata. La proprietà riguarda la probabilità non condizionata alla calibrazione e solo i tre modelli specificati, a parità di scenario. Non si trasferisce automaticamente ai mercati.

## Riproduzione

Usare Linux con Python 3.12, i pacchetti in requirements.txt e g++ con C++17. Dalla radice del pacchetto il comando seguente ricompila la ricorrenza e ripete tutte le analisi sui CSV inclusi. Riscrive i riepiloghi. Conservare una copia per il confronto.

```bash
bash run_checks.sh
```

Per ripetere anche le due nuove simulazioni, lavorare in una copia e spostare i due CSV prodotti in precedenza. Il programma riprende da un file già presente che contenga repliche complete. Il parametro 8 è il numero di processi. Non disabilitare le asserzioni di Python.

```bash
mkdir -p originali
mv out/nulls_600000.csv out/nulls_960000.csv originali/
BANK_BACKEND=fftw python source/extend.py 8
BANK_BACKEND=fftw python source/crosscheck.py
bash run_checks.sh
```

Il backend fftw richiede libfftw3.so.3 e accelera le trasformate lunghe del generatore. Omettendo BANK_BACKEND si usa SciPy. I kernel spettrali usano sempre SciPy. I piccoli scarti di arrotondamento sono verificati rispetto al codice originale su tutti e quattro i casi della replica 0 per ciascuna nuova durata. Il controllo completo sui due casi precedenti richiede scarti inferiori a 1e-8. Gli input storici sono inclusi per la verifica. Per rigenerare anche il file a 360.000 con il codice originario si può usare, in una copia, il comando seguente.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RECORD_LENGTH=360000 STRIDE=2000 SIM_SEED=20261222088 WORKERS=8 OUTPUT_CSV=out/nulls_360000.csv python source/null_control.py 399
```
