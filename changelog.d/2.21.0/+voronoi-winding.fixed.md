The vertices of a face from `seams_voronoi_find` and `chill::voronoiCells` go
round the face outwards, as both headers say. The faces of most cells had them
in the other order. Areas, volumes, neighbours and shifts stay the same.
