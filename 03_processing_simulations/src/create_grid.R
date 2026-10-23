# function

create_grid <- function(data, coords, cellsize = 0.5, crs = "EPSG:4326") {
  
  map_data_wgs <- sf::st_as_sf(data, 
                               coords=coords,
                               crs=crs,
                               remove=FALSE) 
  
  grid_geometries <- sf::st_make_grid(
    sf::st_bbox(map_data_wgs) + 
      c(-cellsize/2, -cellsize/2,
        cellsize/2, cellsize/2),
    what="polygons", cellsize=cellsize)
  
  grid_out <- data.frame(id = 1:length(grid_geometries)) %>%
    mutate(geometry = grid_geometries) %>%
    sf::st_as_sf(crs=crs) %>%
    sf::st_join(map_data_wgs)
  
  return(grid_out)
}