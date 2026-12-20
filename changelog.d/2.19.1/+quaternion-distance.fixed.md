Quaternion distances identify both signs of a rotation and preserve small
angles. The engine uses the acute angle between the quaternion axes in
rgsafemath. Scaled chord lengths cover angles whose squares underflow.
Nonzero rescaling of either quaternion leaves the distance unchanged.
