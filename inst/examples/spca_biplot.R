library(sf)
data(wheat, package = 'paar')

# Transform the data.frame into a sf object
wheat_sf <- st_as_sf(wheat, coords = c('x', 'y'), crs = 32720)

# Run the kmspc function
kmspc_results <- kmspc(wheat_sf, number_cluster = 2:4)

# Biplot of the first two spatial components
spca_biplot(kmspc_results)

# Colouring the sites by the three-zone classification shows which variables
# drive the separation between management zones
spca_biplot(kmspc_results, cluster = "Cluster_3")
