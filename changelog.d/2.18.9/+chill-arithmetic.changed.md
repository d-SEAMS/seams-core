CHILL and CHILL+ apply the selected summation and dot product to the same
seven real harmonics in row, CSR, fused and distributed calculations.
Compensated reductions keep the SIMD polynomial evaluation and avoid
reconstructing neighbour rows from CSR indices. A four-bond shell uses
one SIMD batch and accumulates its four Dot2 correlations together.
