# Potenza della correlazione incrociata

Il supplemento Rolling_Power_v2.tex si compila con pdfLaTeX in due passaggi. Il modello teorico fa riferimento al Teorema S1 di Fractional_EWMA.tex nel progetto Overleaf v4. Qui sono inclusi i risultati già calcolati e il codice. L'esecuzione riscrive i CSV e la figura nella directory di lavoro. Usare una copia per conservare i risultati originali.

## Verifica con i dati già presenti

Su Linux con Python 3.12.16 e i pacchetti elencati in requirements.txt

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python check.py
python replay.py
python validate.py
python assess.py
python contrasts.py
python split_sensitivity.py
python figure_long.py
```

check.py verifica le matrici, le varianze e la griglia. replay.py ripete la replica 0 nei tre scenari EXP-085. validate.py ricalcola i risultati precedenti a partire dai tre CSV delle statistiche.

## Riproduzione delle simulazioni

Eseguire nell'ordine indicato. power.py e direct.py usano quattro processi ciascuno. I due programmi vengono lanciati in sequenza. Non usare python -O perché disattiva i controlli con assert.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
unset RECORD_LENGTH OUTPUT_CSV SIM_SEED STRIDE
python fixed.py > fixed.txt
python power.py
python refine.py
python analytic.py > analytic.txt
python plots.py
python check.py > check.txt
RECORD_LENGTH=120000 OUTPUT_CSV=short.csv python direct.py
RECORD_LENGTH=360000 OUTPUT_CSV=direct.csv python direct.py
python replay.py > replay.txt
python validate.py > validation.txt
```

## Nuove simulazioni a 600.000 e 960.000 osservazioni

I due CSV completi sono inclusi. Per ripetere da zero le nuove simulazioni, lavorare in una copia del pacchetto e spostare direct_600000.csv e direct_960000.csv fuori da quella copia. Lo script riprende le righe già calcolate se trova questi file. Verificare che siano quelli originali prima di riprendere.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python gaussian_long.py
python matched_moments.py
python run_long.py 8
python replay_long.py
python assess.py
python contrasts.py
python split_sensitivity.py
python figure_long.py
```

Il parametro 8 indica il numero di processi. Ridurlo se la memoria disponibile è limitata. run_long.py riutilizza le stesse due serie di rumore frazionario nei tre scenari e duplica lo stato del generatore prima di aggiungere salti o variare il coefficiente AR. replay_long.py confronta la prima replica con direct.py alle due nuove durate e con i file preesistenti alle durate inferiori. I file direct_600000.csv e direct_960000.csv hanno 1197 righe ciascuno, 399 per scenario.

- gaussian_long.csv aggiunge i due disegni a passo 2000, con 100 blocchi di calibrazione e test ciascuno. Con results.csv si ottengono 24 disegni. gaussian_moments.csv riporta media e deviazione standard delle statistiche gaussiane. matched_moments.py controlla le quattro stime sul modello limite ripetendo le estrazioni.
- comparison.csv raccoglie i risultati da usare per il confronto. integrated indica la potenza mediata su tutte le calibrazioni ammissibili. mean è la media equiponderata dei tre scenari. jk_se è l'errore standard jackknife con eliminazione di un indice condiviso. lo e hi sono intervalli puntuali al 95% sulla scala logit, riportati in probabilità. lower_fwer95 è il limite inferiore simultaneo approssimato per gli otto confronti delle due nuove durate, con correzione di Bonferroni. I limiti quantificano solo l'incertezza Monte Carlo. boot_lo e boot_hi sono i percentili 2,5 e 97,5 di 9999 ricampionamenti congiunti per indice. Non rappresentano nuove serie simulate.
- differences.csv confronta le durate mantenendo lo stesso indice in ciascun ricampionamento. diagnostics.csv riporta conteggi su 200 test, soglie, medie e dispersioni. scenario_contrasts.csv confronta per indice il caso nullo, quello concorde e la distanza tra le due medie. Il confronto vol meno gauss mantiene anche la fase AR, mentre i salti consumano numeri casuali prima di scegliere la fase. Le differenze con salti descrivono i generatori complessivi.
- split_sensitivity.csv riepiloga 20000 suddivisioni casuali degli stessi 399 indici a ciascuna durata. Le colonne p05 e p95 descrivono la sensibilità alla suddivisione del campione. Non sono intervalli di confidenza sulla potenza. La frequenza finale indica quante volte la frazione di rifiuti nelle 200 prove raggiunge almeno l'80%.
- direct_power.pdf è la figura P2. Compilare il supplemento con entrambe le figure nella stessa cartella. Per il confronto con l'80% usare la potenza integrata insieme all'incertezza, mantenendo distinti media dei tre scenari e singoli casi.

## Dati e interpretazione

- fixed.csv contiene 96 stime dei parametri del modello. power.py usa i coefficienti s e kappa del supplemento precedente. response.py riproduce la quadratura di kappa se eseguito separatamente.
- results.csv riunisce i 22 disegni di power.py e refine.py. Le 2244 righe includono 51 semiampiezze delta e due versi sign. La variabile delta nel CSV corrisponde a Δ nel testo. Il rapporto di passo è step/W. power, lo e hi indicano la stima principale e l'intervallo Monte Carlo puntuale. pooled e local sono confronti diagnostici. approx.csv contiene l'approssimazione normale a griglia finita.
- previous.csv deriva da repliche.csv in risultati_EXP085.zip, filtrato per prezzi=10000 e passo=200. I campi replica, scenario, costante e concorde sono rinominati rep, scenario, null e alt. Seme 20261222085. Questo estratto è sufficiente per riprodurre le analisi sui dati archiviati.
- short.csv e direct.csv sono le statistiche per 120000 e 360000 osservazioni a passo 2000, seme 20261222088. In ciascun file i tre scenari condividono indici e numeri casuali. I casi gauss, vol e salti includono tutti un coefficiente AR variabile. Il secondo aggiunge volatilità comune, il terzo anche salti comuni. Il test diretto riguarda la sola concordanza contro memoria costante e richiede calibrazione specifica per scenario.
- validation.csv contiene soglia, falsi positivi e potenza per la suddivisione 199+200. Gli intervalli lo e hi sono di Wilson sulla potenza condizionata alla soglia. integrated media su tutte le calibrazioni che escludono l'indice valutato. jk_se è l'errore standard jackknife su tale stima. validation.txt contiene anche le medie e la differenza appaiata fra durate. Le due durate condividono il seme per indice ma non sono un troncamento della stessa traiettoria.
