<!-- https://docs.dseams.info/api/struct_ring_PackingCertificate.md -->

# struct ring::PackingCertificate {#struct-ring-packingcertificate}

## Overview {#overview}

Proof that the reported number of equatorial rings is maximum. [More…](#details-structring-1-1-packing-certificate)

## Detailed Documentation {#detailed-documentation}

Proof that the reported number of equatorial rings is maximum.

method 1: the mutual-conflict graph is the line graph of a bipartite graph, and a matching equals a König cover. method 2: a component was solved by branch-and-bound. The cover is a clique partition (an upper bound). When it equals the set, that partition is the certificate; otherwise the exhausted search is. method 3: no component needed that search. A declined component of more than 20 vertices took an exact bounded path. A bipartite component of at most 512 vertices takes the full König path, including the repair walk when the rank-greedy set is short of the maximum. A bipartite component of 513 to 4096 vertices uses that matching only when the rank-greedy set is already maximum; a short greedy set falls back to branch-and-bound. A non-bipartite component is treewidth DP when it has at most 512 vertices and minimum-degree elimination width at most 11. The König and DP sets are the lexicographically least maximum set in rank order. Components of 20 or fewer vertices, bipartite components past 4096 vertices, and every other declined component stay on method 2.
