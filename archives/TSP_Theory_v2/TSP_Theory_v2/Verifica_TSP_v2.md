# Verifica delle dimostrazioni e dell’originalità per IEEE TSP

22 dicembre 2026 · Revisione interna della bozza TSP_Theory.pdf · Testo rivisto in TSP_Theory_v2.pdf

## Giudizio

La struttura delle tre dimostrazioni originarie regge sotto le ipotesi dichiarate. La questione principale era distinguere la covarianza della legge gaussiana limite dalla convergenza della covarianza degli stimatori. La v1 esplicitava questa lacuna. Nella v2 il Teorema 4 propone un argomento aggiuntivo per i minimizzatori esatti. Richiede un controllo esterno come ogni nuova dimostrazione. La revisione è stata condotta sul medesimo progetto con calcoli separati. Non costituisce una certificazione indipendente o una ricerca esaustiva di priorità.

La rivendicazione più difendibile riguarda **il coefficiente esplicito di covarianza degli errori di stima su griglie interlacciate di densità positiva, con finestre traslate, e la correzione a guadagno fisso sotto ipotesi distinte**. Terrei i Teoremi 1 e 3 al centro del lavoro, il 2 come estensione al modello frazionario e il 4 come giustificazione tecnica in appendice.

## Controllo matematico

| Passaggio | Verifica e portata |
|---|---|
| Criterio e linearizzazione, pp. 1–3 | Con rango pieno e potenze positive, il logaritmo della somma di esponenziali ha Hessiana definita positiva. Rimosso il logaritmo per trovare il minimo, l’espansione è locale in parametro. La massima norma delle righe cresce come log N e i momenti medi sono limitati. Questo giustifica l’espansione uniforme sulla palla di raggio costante diviso radice di N. |
| Teorema 1, pp. 2–4 | La contrazione gaussiana richiede sia la somma sia la differenza delle frequenze. A scarto intero fissato la differenza sopravvive solo per parità compatibile. La somma svanisce perché l’estremo relativo è strettamente inferiore a 1/2. Parseval discreto e continuo controllano il resto. Per N dispari la parità non è definita modulo N. Il passaggio attraverso scarti interi fissati evita quell’errore. |
| Caso esatto, p. 4 | Per N pari e profilo discreto invariante alla mezza traslazione, entrambi i momenti incrociati dei blocchi gaussiani si annullano. Segue indipendenza esatta fra i fit di parità opposta. Con N = 9999 il risultato generale è asintotico. Con rumore bianco e finestre coincidenti l’indipendenza fra parità è esatta anche con N dispari. |
| Sovrapposizione, p. 5 | La lunghezza dell’intersezione di un arco di lunghezza L con il suo traslato di mezzo periodo è max(2L−1,0). La covarianza fra parità opposte raggiunge il massimo a mezza finestra. La centratura incorpora le dipendenze a ritardo positivo con segno negativo. I denominatori di Pearson sono casuali. |
| Teorema 2, p. 6 | Per il filtro reale pari correttamente specificato la varianza del residuo di Fourier è O(1/k), il bias dell’ordinata normalizzata O(log(2k)/k). La norma di Frobenius del residuo al quadrato è O(log N). La piccolezza del massimo peso rende trascurabili i termini misti senza postulare indipendenza dei bin. Il filtro è bilatero. Lo spettro marginale da solo non identifica le fasi fra canali. |
| Teorema 3, pp. 7–9 | Segni comuni indipendenti nel tempo preservano la legge del modello. L’assenza di diagonale lascia soltanto coppie temporali identiche. Il troncamento della storia ha errore geometrico per guadagno fisso. Il controllo delle masse incidenti su ogni tempo dà concentrazione della covarianza condizionale. La sostituzione dei segni con gaussiane usa la piccolezza della norma operatore. |
| Termine q, p. 8 | Il secondo regressore è 2−2 cos(2πk/N). I pesi di d sono ortogonali sia alla costante sia al secondo regressore. Il coefficiente di ritardo 1 è quindi esattamente nullo. La correzione parte dal ritardo 2. Questa proprietà dello score non garantisce robustezza a tutti i processi AR. |
| Corollario, p. 9 | Con α che tende a zero e Nα crescente senza limite, la stima di scala converge in media quadratica. I momenti inversi uniformi permettono il confronto dei prodotti tramite i segni. Il caso α = 0,04 rimane nel Teorema 3. |
| Teorema 4, pp. 10–11 | Per ottenere integrabilità uniforme si controllano gradiente e curvatura con momenti di ogni ordine fissato. Per EWMA la diagonale della Hessiana è limitata dal basso con alta probabilità attraverso la media dei moduli delle innovazioni e la media delle varianze storiche. Fuori dall’evento favorevole si usa la coercività del criterio e una stima della probabilità di potenze spettrali vicine a zero. Il termine raro è così trascurabile anche dopo normalizzazione. |

### Cosa resta fuori

- Non è provata la composizione di memoria lunga ed EWMA stimata. Per innovazioni dipendenti nel tempo la moltiplicazione per segni arbitrari può cambiare la legge. La proprietà condizionale delle surrogate dell’esperimento sui mercati richiede un’ipotesi propria.
- Le dimostrazioni assumono un numero fisso di finestre e spostamenti relativi fissati. La sequenza con passo assoluto 200 e N crescente è un problema diverso. I risultati ammessi per la banda sono a frazione positiva, non quelli del local Whittle con frazione tendente a zero.
- La v2 tratta un minimo teorico esatto e una storia EWMA infinita. Il programma usa inizializzazione finita, soglie numeriche e tolleranza fissa. Per trasferire il Teorema 4 al codice in senso asintotico occorre un controllo dell’errore in media quadratica sulla scala della radice di N. Il primo campione circolare della routine viene scartato.
- I confronti di EXP-085–087 interessano anche modelli fuori dalle prove. La quasi cancellazione media di EXP-085 e il 24,5% di falsi positivi in un trasferimento di soglia di EXP-087 non sono conclusioni dei teoremi. La pendenza esplorativa di EXP-080 non equivale a prova di un mutamento della memoria latente.

## Precedenti più vicini e rischio di sovrapposizione

La ricognizione ha coperto pagine degli editori, manoscritti degli autori, arXiv e archivi accademici. Le ricerche hanno incluso skip sampling, Fourier frequency subsampling, orthogonal samples, tapered frequency spacing, weighted periodograms, overlapping local Whittle, modulated time series, fourth-order Whittle covariance, FEXP e joint exact local Whittle. Le indicazioni su teoremi ed equazioni si riferiscono alle versioni consultate. Per alcuni articoli è disponibile soltanto la scheda o l’abstract. Non è stato svolto uno spoglio completo di Scopus, Web of Science o IEEE Xplore.

1. **Rischio elevato per l’idea di separare le frequenze.** [McElroy e Politis, Biometrika 2024](https://doi.org/10.1093/biomet/asae039), [manoscritto degli autori, Teorema 4.1 e discussione della (19)](https://mathweb.ucsd.edu/~politis/PAPER/BKA/SkipsamplingMain_Jan2024.pdf). Per medie spettrali stazionarie con pesi limitati a variazione limitata, la covarianza fra sottocampioni distinti è O(1/T). Moltiplicando per b, la taglia del sottocampione, si ottiene O(b/T). Nella procedura di sottocampionamento b/T tende a zero. Qui il rapporto fra bin per parità e lunghezza della finestra tende a ν/2. Un limite d’ordine analogo lascerebbe aperto il valore del coefficiente. Non si può applicare direttamente quel teorema al nostro profilo logaritmico e alla modulazione non stazionaria.
2. **Rischio elevato per la dipendenza quadratica sulla stessa griglia.** [Nielsen e Shimotsu, 2007](https://doi.org/10.1016/j.jeconom.2006.10.008), [Teorema 2 del manoscritto consultato](https://citeseerx.ist.psu.edu/document?doi=a23d3078dbf54d6020e157e8164eeb3aafea3c7f&repid=rep1&type=pdf). Il prodotto di Hadamard della matrice di lungo periodo con se stessa dà il precedente diretto per la correlazione al quadrato. Il loro exact local Whittle e il nostro criterio a banda relativa fissa hanno regimi diversi.
3. **Rischio elevato per gli ingredienti del metodo.** [Faÿ et al., 2009](https://doi.org/10.1016/j.jeconom.2009.03.005) trattano il diradamento con taper e pooling. [Subba Rao, 2018](https://doi.org/10.1111/jtsa.12269) usa prodotti traslati per costruire campioni ortogonali anche per score Whittle. Il modello log-spettrale appartiene alla famiglia [FEXP](https://arxiv.org/abs/1007.3823), con una sola armonica dopo aver assorbito l’intercetta.
4. **Rischio elevato per le tecniche di dimostrazione.** [Giraitis e Koul, 2013](https://doi.org/10.3150/12-BEJ456) trattano somme pesate e approssimazione tramite innovazioni. [Kreiss e Paparoditis, 2023](https://doi.org/10.1093/biomet/asac044) esplicitano la dipendenza della covarianza Whittle dalla struttura di quarto ordine. Il termine D è una specializzazione interpretabile tramite i cumulanti dei residui.
5. **Sovrapposizione parziale per le finestre.** [Johnson e Long, IEEE TSP 1999](https://www.scp.byu.edu/mers/long/papers/TSP1999MayJohnson.pdf) considerano stime di potenza su bin e segmenti sovrapposti. [Arteche e Martins, 2025](https://doi.org/10.1111/jtsa.12782) stimano una funzione di memoria variabile. La loro Osservazione 1 limita il teorema distributivo a blocchi non sovrapposti. [Leon et al., IEEE TSP 2022](https://doi.org/10.1109/TSP.2022.3187196) offrono un precedente tematico multivariato e multifrattale con approssimazione Whittle.
6. **Sovrapposizione parziale per la modulazione.** [Jentsch e Subba Rao, 2015](https://doi.org/10.1016/j.jeconom.2014.09.010) studiano dipendenze fra frequenze per test di stazionarietà multivariata. [Guillaumin et al., 2017](https://doi.org/10.1111/jtsa.12244) trattano serie modulate. L’identità di Parseval per la proiezione sulle armoniche dispari è elementare. La questione scientifica è come tale proiezione emerga dalla legge congiunta dei fit.

**Valutazione per il manoscritto.** Fra le fonti esaminate non ho individuato un enunciato che dia la stessa formula congiunta per le due parità, il profilo normalizzato troncato sull’intersezione e il fit con parametro di disturbo. Lo stesso vale per il coefficiente esplicito della correzione EWMA e la sua cancellazione nel contrasto di covarianze. Questo supporta una rivendicazione circoscritta. Resta il rischio che un revisore giudichi il risultato una conseguenza relativamente diretta di teoria esistente. Per evidenziare l’utilità della formula mostrerei in primo piano la previsione su uno e due cicli a parità di energia, il massimo a mezza finestra e l’errore di calibrazione prodotto trascurando il termine di quarto ordine. I nuovi risultati sui momenti sono garanzie tecniche, senza pretesa di primato.

## Controlli riproducibili

Lo script audit.py richiede NumPy e SciPy. Non importa le funzioni del simulatore. Risultati completi in audit.txt.

| Controllo | Esito |
|---|---|
| Contrazione nel dominio del tempo contro somma Fourier, 144 configurazioni | Massimo scarto assoluto 2,92 × 10⁻¹⁶ |
| Sei profili a mezza periodicità con N pari | Massimo modulo 7,61 × 10⁻¹⁸ |
| Enumerazione di 8192 vettori di segni comuni, finestre di lunghezza 10 con scarto 3 | Scarto 6,94 × 10⁻¹⁸ |
| Integrale di Fejér contro forma Toeplitz frazionaria, 9 combinazioni di d e bin | Massimo scarto 4,78 × 10⁻¹⁴ |
| Centratura su 400 finestre, ρ = 1, passo relativo 200/9999 | −0,02936755 |
| Coefficiente continuo B₁ | 1,03 × 10⁻¹⁶, compatibile con lo zero analitico |

Le verifiche coprono coefficienti e indicizzazione. Nessun numero finito di prove numeriche stabilisce un teorema asintotico. Le tabelle Monte Carlo della v1 sono riprese dai risultati originali, senza rigenerare tutte le repliche durante questa revisione.

