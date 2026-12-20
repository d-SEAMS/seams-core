Packed Dot2 matrix products use the rgsafemath matrix kernel. Products with
padding or error bounds share a single transpose. Finite means avoid copying
the input when every value is finite.
