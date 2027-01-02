Horn fits now use the same column products and residuals as the
standalone routines without allocating temporary matrices for the
covariance, quaternion or rotation. The centered coordinates of up
to 32 point pairs fit on the stack.
