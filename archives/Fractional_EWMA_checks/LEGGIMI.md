# Memoria frazionaria ed EWMA — controlli del supplemento

Revisione interna. Modello ARFIMA(0,d,0) gaussiano. α = 0,04. Le prove sono in Fractional_EWMA.pdf e nel sorgente incluso nel progetto Overleaf aggiornato. La legge congiunta è locale intorno a H = 0,5. Il teorema a parametro fisso riguarda la scala delle somme e quello sulla consistenza riguarda un intorno non quantificato di d = 0. Le simulazioni non riguardano il generatore fGn con AR e volatilità comune del benchmark di mercato.

Python 3, NumPy, SciPy e Matplotlib. Eseguire in una cartella separata per conservare i dati originali. Tutti i semi sono nei programmi. Nessun dato esterno richiesto.

1. OPENBLAS_NUM_THREADS=1 python3 response.py > response.txt
2. python3 paired.py > paired.txt
3. python3 cross.py > sizes.txt
4. python3 blocks.py > blocks.txt
5. python3 figure.py

response.py valuta la derivata con quadratura e interpolazione di log L. coefficients.csv usa banda 0,2 e ordine di quadratura 96. Le altre bande sono nel log. paired_N.npy ha assi replica, ordine frazionario (negativo, nullo, positivo), trattamento (grezzo, EWMA), parità (pari, dispari). cross_N.npy ha assi replica, ordine (nullo, positivo), traiettoria (X, Y coincidente, Y traslata), parità. Il seme comune fra alcuni scenari non autorizza a trattare le differenze fra dimensioni come indipendenti. Le stime sono quelle non lineari del progetto in estimator.py. Il primo campione circolare di ewma viene scartato insieme al riscaldamento. blocks.csv contiene le medie e gli errori standard fra 192 traiettorie. Il grafico è in blocks.pdf. Non è stato osservato un plateau conclusivo per d negativo.

La quadratura usa un prodotto troncato e spline. Le verifiche a due risoluzioni sono controlli di stabilità. Le differenze di pendenza e covarianza sono appaiate. I risultati numerici non certificano la validità dei teoremi e non sostituiscono la revisione indipendente.
