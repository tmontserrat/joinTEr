# Protocol del pilot LINE-1

Entrada GRCh38 primària, RepeatMasker 4.1.8 i Dfam 3.9. Les coordenades de
consens provenen de l’auditoria dels models dividits de LINEpedia. Les files
LINE/L1 amb grup HAL1 queden fora del pilot canònic. Els cromosomes 21 i 22
són de desenvolupament. Els cromosomes 19 i 20 queden reservats per a
l’avaluació final. Els catàlegs externs es fan servir per avaluar.

Comparadors amb les mateixes files d’entrada: fila individual, agrupació
original per ID i agrupació per ID i cadena. L’ID original es conserva com a
proveniència. Les coordenades genòmiques són 0-based, semiobertes.

1. Colinearitat i nidificació. Un candidat colineal ha de mantenir un marc
   comparable i la progressió en el consens, amb tolerància per delecions.
   Es poden retirar de la distància els SINE sencers ben anotats i els
   LINE-1 interns d’una sola fila amb extrems propis corroborats.
2. Inversió 5′. Un candidat pot canviar una vegada de cadena, des del tram
   invertit cap al tram directe que arriba al 3′. El pilot exigeix un únic
   parell de límits corroborats per TSD i poli(A) per a aquesta topologia.
3. Només si el diagnòstic en desenvolupament motiva un canvi. Cal
   congelar la tria abans de calcular les mètriques de chr19 i chr20.

S’han de reportar denominadors i errors en les proves sintètiques d’una
inserció fragmentada, una nidificació, una inversió i dues còpies
independents. Estimar el rendiment natural als gaps sintènics recuperats en
dues espècies, si n’hi ha prou, i publicar concordança amb L1Base i L1Farm.
La prova en gaps sintènics cobreix una mostra seleccionada de loci i no
estima la FDR a escala genòmica. Els límits de L1Base contenen flancs.

## Tria abans d’avaluar chr19 i chr20

La versió 3 és el candidat final. Afegeix a la versió 2 una projecció local
de 90 nt al consens de Dfam quan exactament una de les dues files adjacents
del mateix model té el marc ambigu. El desenvolupament mostra recuperació
parcial del control simulat i concordança agregada igual a la versió 2 en
els catàlegs. Es reportaran també les versions 1 i 2 als cromosomes reservats.
El control d’inversió amb flanc substituït conserva la geometria del candidat
i mesura l’acceptació quan es trenca deliberadament l’evidència dels extrems.
