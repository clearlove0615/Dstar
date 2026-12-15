library(igraph)
library(microbenchmark)
library('Matrix')
library(openxlsx)

# Shannon entropy
entropia<-function(a)
{
  a<-a[which(a>0)];
  -sum(a*log(a));
}

# Compute node distance distribution matrix (based on degree information)
compute_distance_distribution <- function(deg, n) {
  # Create distance distribution matrix of size (n+1) x 2
  P <- matrix(0, nrow = n + 1, ncol = 2)
  
  # Nodes in the original network (1 ≤ i ≤ n)
  for (i in 1:n) {
    P[i, 1] <- (deg[i] + 1) / n  # Proportion of nodes at distance 1
    P[i, 2] <- 1 - P[i, 1]       # Proportion of nodes at distance 2
  }
  
  # Leader node (i = n+1)
  P[n + 1, 1] <- 1  # Leader node is at distance 1 to all nodes
  P[n + 1, 2] <- 0  # No nodes are at distance 2 from the leader node
  
  return(P)
}

# NND function (based on the new distance distribution matrix)
nnd<-function(P, n){
  # Compute average distance distribution
  pdfm<-colMeans(P)
  
  # Compute entropy for each row and take the average
  row_entropies <- apply(P, 1, entropia)
  avg_row_entropy <- mean(row_entropies)
  
  # Compute entropy of the average distribution
  pdfm_entropy <- entropia(pdfm)
  
  # Calculate NND
  norm<-log(3)  # Augmented network diameter is 2, hence use ln(3)
  nnd_value <- max(c(0, pdfm_entropy - avg_row_entropy)) / norm
  
  return(c(pdfm, nnd_value))
}

# Main function: calculate D*
D_star<-function(g,h,w1,w2){
  
  first<-0
  second<-0
  
  N<-length(V(g))
  M<-length(V(h))
  
  # Extract node degrees
  deg_g <- degree(g)
  deg_h <- degree(h)
  
  # Compute distance distribution matrices
  P_g <- compute_distance_distribution(deg_g, N)
  P_h <- compute_distance_distribution(deg_h, M)
  
  # Compute NND values
  pg <- nnd(P_g, N)
  ph <- nnd(P_h, M)
  
  # Create PM matrix (consistent with the original code)
  PM<-matrix(0,ncol=max(c(2,2))) # Only two distance values are used here
  
  PM[1:2] = pg[1:2]
  PM[1:2] = PM[1:2] + ph[1:2]
  PM<-PM/2
  
  # Calculate J1: node-level difference (consistent with the original code)
  first<-sqrt(max(c((entropia(PM)-(entropia(pg[1:2])+entropia(ph[1:2]))/2)/log(2),0)))
  
  # Calculate J2: edge heterogeneity difference
  second<-abs(sqrt(pg[3])-sqrt(ph[3]))
  
  # Calculate the final D* value
  D_star_value <- w1*first + w2*second
  
  return(D_star_value)
}




# Define edges (node 1 connects to 2 and 4, node 3 connects to 4; node numbering starts from 1)
edges1 <- matrix(c(
  1, 2,  # Node 1 - Node 2
  1, 4,  # Node 1 - Node 4
  3, 4   # Node 3 - Node 4
), ncol = 2, byrow = TRUE)

# Create network object
g <- graph_from_edgelist(edges1, directed = FALSE)  # Undirected network



# Define edges (node 1 connects to 2 and 4, node 3 connects to 4; node numbering starts from 1)
edges2 <- matrix(c(
  1, 2,  # Node 1 - Node 2
  1, 3,  # Node 1 - Node 4
  3, 4   # Node 3 - Node 4
), ncol = 2, byrow = TRUE)

# Create network object
h <- graph_from_edgelist(edges2, directed = FALSE)  # Undirected network 


D_star(g,h,0.5,0.5)
