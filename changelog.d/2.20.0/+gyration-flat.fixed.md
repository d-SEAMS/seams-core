`SEAMS_CV_GYRATION_VOLUME` and its gradient are accurate for thin
clusters. For a needle of eight atoms whose two small gyration
eigenvalues are 1e-8 of the large one, the relative error of the volume
falls from 4e-3 to 4e-9. At 1e-9 the volume was 0, although the
documented limit for a flat cluster is 1e-10. The volume, the flatness
test and the gradient now use the principal axes of the gyration tensor
from Jacobi rotations.
