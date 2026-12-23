# EXP-085, EXP-086 e EXP-087 • Validazione di Whittle incrociato

Linux, Python 3.10+, stesso ambiente del progetto. Estrarre EXP085_086_087 accanto alla cartella esame che contiene ris2_10K_fun_mathlab_100_2, oppure direttamente in esame. Entrare in EXP085_086_087 e avviare

```bash
python3 -u avvia.py
```

Per impostare manualmente il percorso dei riferimenti di EXP-086 usare

```bash
EXP_ESAME=/percorso/esame python3 -u avvia.py
```

Se servono dipendenze, python3 -m pip install -r requirements.txt. I tre programmi usano 8 processi di calcolo ciascuno, 24 in totale, oltre ai processi di gestione. Le librerie numeriche sono impostate su un thread per processo. I test sono sintetici. Non servono prezzi, GPU o MATLAB. Solo EXP-086 richiede i riferimenti Hmin originali. Se non li trova, gli altri due proseguono. In quel caso riavviare solo EXP-086 con EXP_ESAME=/percorso/esame python3 -u EXP086/run.py --workers 8. Verificare che il numero di file nei metadati corrisponda ai riferimenti precedenti (110619, con 99 istanze per H 0,36, 0,40 e 0,41).

## Esecuzione e ripresa

- Usare un terminale che rimanga aperto. Messaggi anche in EXP085.log, EXP086.log, EXP087.log. È possibile avviare separatamente ciascun run.py.
- Ctrl+C interrompe il gruppo in primo piano. Riutilizzare lo stesso comando, ambiente, riferimenti e cartella. I checkpoint completi vengono riutilizzati. È consentito variare il numero di worker nell'avvio singolo. Ogni programma ha un blocco separato.
- --limite 8 esegue al massimo altri otto lavori reali per test. Rilanciare senza limite per continuare. I tempi stimati iniziali sono indicativi. EXP-085 nelle prime 199 basi fa anche le surrogate, perciò le successive sono più veloci.
- --solo-report ricostruisce il report a programma fermo. --prova usa cartelle distinte, campioni ridotti, senza Hmin e con griglia alleggerita in EXP-085. Nessun valore scientifico per questi risultati.
- Inviare EXP085/ris_EXP085/risultati_EXP085.zip, EXP086/ris_EXP086/risultati_EXP086.zip e EXP087/ris_EXP087/risultati_EXP087.zip. Conservare checkpoint e config.json. Gli archivi con suffisso _parziale sono provvisori. Solo stato.json con finale=true denota completamento.

## Protocollo comune

I semi sono 20261222085, 20261222086 e 20261222087. Le condizioni condividono numeri casuali entro replica. Unità indipendente per confronti statistici = replica. Serie sintetiche con H pari a 0,50 per il primo nullo, oppure 0,48 e 0,52 con etichette bilanciate a correlazione zero per il secondo nullo, concordi o discordi per le alternative. Il parametro rho riguarda le innovazioni. Le sigle VAR e DFA indicano variogramma e detrended fluctuation analysis. EWMA causale con peso 0,04 sul quadrato precedente e 1024 campioni iniziali scartati. L'indice split è la media simmetrica fra le due correlazioni incrociate di H stimato su frequenze pari e dispari.

repliche.csv contiene correlazioni e contrasto (r concorde meno r discorde)/2. sintesi.csv riporta medie e conteggi validi. I valori indefiniti sono esclusi e non sostituiti con zero. In test.csv il verso +1 identifica la coda superiore, −1 la coda inferiore. Quota di rigetti al livello nominale 5% sul medesimo nullo = stima dei falsi positivi. Sulle alternative misura la potenza direzionale. Si usa (1 + numero di valori di calibrazione almeno altrettanto estremi) / (1 + n_cal). Intervalli Wilson puntuali condizionati alla calibrazione, senza correzione multipla o incertezza della soglia. Confrontare la potenza tenendo conto dei falsi positivi. I due nulli sono operativamente differenti. I risultati non vanno trattati come prove di equivalenza.

## EXP-085 • Serie continue e sovrapposizione

1197 lavori = 399 basi per 3 scenari (gaussiano, scala comune lognormale, stessa scala con salti comuni). Rho 0,99. 120000 rendimenti dopo il riscaldamento. H variabile in 12 blocchi da 10000, selezione fra traiettorie fGn con stesso driver come EXP-083. Non è un modello multifrazionario generale. AR comune ±0,10 con inversioni ogni 15000 e fase casuale. Il filtro e l'EWMA mantengono lo stato ai confini.

Finestre da 10000 e 20000 prezzi, bin 5–2000 e 5–4000. Passi 100, 200, 1000, 5000 e disgiunto pari alla lunghezza in prezzi. Le finestre sono sottocampionate sulla stessa griglia di inizi e usano gli stessi segnali. Per le disgiunte restano solo 12 o 6 osservazioni per correlazione. La differenza fra passi risente anche della numerosità e della fase.

Prime 199 basi per calibrazione, ulteriori 200 per test. Matching usa traiettorie nulle simulate nello stesso scenario. Segni_pool usa una randomizzazione a segni comuni per ciascuna delle 199 basi nulle indipendenti, prima di estrarre le finestre. È una calibrazione aggregata. Non replica il test condizionale con 3999 surrogate per ogni singola traiettoria di EXP-080. sign_C e sign_I sono vuoti per le basi di test. Valutare bias, dispersione, rigetti e potenza soprattutto al passo 200.

## EXP-086 • Benchmark e ablazione

1194 lavori = 199 basi (99 calibrazione, 100 test) × 2 rho (0,90 e 0,99) × 3 scenari. Ogni pannello contiene 48 finestre indipendenti di 9999 rendimenti. AR ±0,10 con inversione in metà delle finestre. Le 13 varianti operano su segnali appaiati.

1. Whittle, split, Whittle_EWMA e split_EWMA costituiscono l'ablazione fattoriale. Medesimo criterio profilato con termine q e bin 5–2000. Il modello completo usa tutti i bin senza separazione.
2. LW250 usa local Whittle sui primi 250 bin. Wavelet_log e wavelet_Whittle usano trasformata ortonormale Daubechies a quattro coefficienti, decimazione, convoluzioni valide senza padding, livelli 3–8. Il primo stima la pendenza log-varianza, il secondo profila una legge di scala con pesi pari al numero di coefficienti. Per local Whittle e wavelet Whittle il parametro d è vincolato a ±0,49. Si tratta di implementazioni di confronto univariate. Riferimento teorico https://doi.org/10.1214/07-AOS527
3. DFA intermedia, variogramma, Hmin su singola finestra e Hmin × VAR riutilizzano i moduli del progetto. Il criterio Hmin non raggruppa il supporto fra finestre.
4. DMA2 e GARCH_DMA2 utilizzano la media mobile retrospettiva sul profilo dei rendimenti centrati, ordine q=2, 18 scale logaritmiche tra 10 e 500 e segmenti completi. Il secondo standardizza prima con GARCH(1,1) gaussiano a varianza obiettivo stimato per finestra. Adattamento ispirato a Horta, Lagoa e Martins (2014), https://ideas.repec.org/a/eee/finana/v35y2014icp140-153.html . Non si replicano esattamente scale, campione finanziario, copule o intero protocollo di contagio. Tutti gli indici sono confrontati con lo stesso criterio di correlazione.

## EXP-087 • Generalizzazione

4788 lavori = 399 basi (199 calibrazione, 200 test) × 12 scenari. Confronto Whittle split grezzo ed EWMA, rho 0,99 e AR ±0,10, 48 finestre indipendenti per pannello. Calibrazione sullo stesso scenario e trasferimento da vol a ciascuno degli altri. Il riferimento vol è una log-scala autoregressiva gaussiana comune con coefficiente 0,98 e deviazione delle innovazioni 0,1. Altri scenari:

- gauss, controllo senza modulazione.
- garch ed egarch, volatilità comune generata da un driver gaussiano esterno. GARCH con omega 0,03, alpha 0,08 e beta 0,89. EGARCH con persistenza 0,97, effetto del modulo 0,12 e coefficiente asimmetrico −0,11. L'asimmetria riguarda il driver della volatilità, non una leva endogena su ciascun rendimento.
- student5, fattore comune di scala da chi quadrato a 5 gradi di libertà. Margini Student standardizzati prima dell'AR.
- rapida e lenta, persistenza 0,8 e 0,998 a varianza stazionaria della log-scala fissata.
- intraday, moltiplicatore periodico 390 campioni con ampiezza 0,55.
- salti e indip, salti comuni o indipendenti tra i due strumenti con probabilità 0,0005 e deviazione 8.
- asincrona, cambio del coefficiente AR del secondo strumento a un istante diverso dal primo.
- rho_mobile, correlazione del driver da 0,50 a 0,99 a metà segmento prima della sintesi spettrale. Non è la correlazione esatta dei rendimenti filtrati.

Le ampiezze e i modelli sono scelte di stress sintetico, non parametri stimati dai mercati. EXP-085 verifica la sovrapposizione. EXP-086 e 087 isolano il confronto fra stimatori e generatori con finestre indipendenti.
