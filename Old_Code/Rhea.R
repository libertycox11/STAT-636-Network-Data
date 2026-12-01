# Rhea
# set your working directory

#testing this again hopefully


#Exploratory Characterization
library(igraph); library(Matrix)


# Load and clean 
edges <- read.table("Amazon0302.txt", comment.char = "#")
G <- graph_from_edgelist(as.matrix(edges) + 1, directed = FALSE)  # SNAP IDs start at 0
G <- simplify(G)         # removes reciprocal duplicates and self-loops

vcount(G); ecount(G)     # 262,111 nodes, 899,792 edges
mean(degree(G))          # 6.87

# Connectivity (2-1) 
components(G)            # 1 component, so the graph is connected

# Summary statistics (2-1) 
# transitivity = clustering coefficient
transitivity(G)          # 0.236 (proportion of “two-step” connections that are also direct connections)
edge_density(G)          # 2.6e-05

# Comparison to ER graph with the same density (3-3)
G_np = sample_gnp(vcount(G), p = edge_density(G))
transitivity(G_np)       # near 0, far below the real network

# Degree distribution (1-1, 2-1) 
degree_vals = 0:max(degree(G))
plot(degree_vals, degree_distribution(G), log = "xy",
     xlab = "Degree", ylab = "Proportion", main = "Degree distribution")

# Explains the spike at degree 5: crawl recorded at most 5 co-purchases per product
table(table(edges[, 1]))

# Hill estimator and Hill plot (3-1) 
deg = degree(G)

t_min = 10
Y = deg[which(deg >= t_min)]
alpha = 1 + 1/mean(log(Y/(min(Y)-0.5)))
alpha

sort.deg = sort(deg, decreasing = T)
alpha_t = sapply(1:5000, function(k) {
  Y = sort.deg[1:k]
  alpha = 1 + 1/mean(log(Y/sort.deg[k+1]))
  alpha
})
plot(alpha_t)

plot(alpha_t, type = "l", ylim = c(3, 4.5),
     xlab = "k (number of top products used)", ylab = "Estimated alpha",
     main = "Hill plot")

# Centrality (2-1)
sort(degree(G), decreasing = T)[1:10]

# Rank products with the most connections by degree centrality

top = order(deg, decreasing = T)[1:10]
data.frame(product_id = top - 1, degree = deg[top])


eigencent = eigen_centrality(G) #not necessarily needed but in notes
sort(eigencent$vector, decreasing = T)[1:10] #same here


#Louvain method

# =====================================================================
# LOUVAIN COMMUNITY DETECTION
# Louvain groups products so there are many edges inside each group and
# few between groups. It does this by maximizing modularity (Q), which
# is defined in the class slides (Exploration and visualization, 13-14).
# =====================================================================

# Louvain makes random choices while it searches, so a different seed
# can give slightly different communities. Fixing the seed means you get
# the same result every time you run the code.
set.seed(636)

# Run Louvain on the network. `louv` stores which community each product
# was placed in.
louv = cluster_louvain(G)

# How many communities Louvain found (192 on your run).
# Louvain chooses this number itself; you don't set it.
length(sizes(louv))

# Modularity Q of the Louvain communities.
# Q = (fraction of edges inside communities) minus (the fraction you'd
# expect if edges were placed at random, keeping each product's degree).
# Q near 0 = no community structure; above about 0.3 = meaningful
# structure. Yours is 0.90, which means very strong communities.
modularity(louv)

# Sizes of the 10 largest communities (number of products in each).
sort(sizes(louv), decreasing = T)[1:10]

# Summary of all community sizes: smallest, median, mean, largest.
# The mean is much bigger than the median, so a few communities are
# huge and most are small.
summary(as.numeric(sizes(louv)))

# Save each product's community number on the graph, so it can be
# compared with product categories below.
V(G)$community = membership(louv)


# =====================================================================
# READ PRODUCT CATEGORIES AND TITLES FROM THE METADATA
# =====================================================================

# Read the parsed metadata file. Each line is "Id:   123",
# "  title: ..." or "  group: Book".
meta = readLines("MetaDataParsed.txt")

# Find which lines are Id, group and title lines. The patterns are
# anchored to the start of the line, so a title containing the word
# "group:" isn't mistaken for a category.
id_idx    = grep("^Id:", meta)
grp_idx   = grep("^  group:", meta)
title_idx = grep("^  title:", meta)

# Pull the product ID number out of each Id line.
ids = as.integer(sub("Id:\\s*", "", meta[id_idx]))

# Category for each product. Products with no group line (discontinued
# products) stay NA. findInterval matches each group line to the Id line
# right above it; +1 converts product ID to igraph's numbering.
category = rep(NA, max(ids) + 1)
category[ids[findInterval(grp_idx, id_idx)] + 1] =
  trimws(sub("^  group:", "", meta[grp_idx]))
V(G)$category = category[1:vcount(G)]

# Title for each product, matched the same way.
title = rep(NA, max(ids) + 1)
title[ids[findInterval(title_idx, id_idx)] + 1] =
  trimws(sub("^  title:", "", meta[title_idx]))
V(G)$title = title[1:vcount(G)]

# How many products are in each category, and how many have none (NA).
table(V(G)$category, useNA = "ifany")


# =====================================================================
# TOP 10 PRODUCTS BY DEGREE, WITH NAMES
# product_id is the original ID from the data files (no adjustment
# needed when looking it up in the metadata).
# =====================================================================
d = degree(G)
top = order(d, decreasing = T)[1:10]
data.frame(product_id = top - 1, degree = d[top],
           title = V(G)$title[top], category = V(G)$category[top])


# =====================================================================
# COMPARING COMMUNITIES TO PRODUCT CATEGORIES
# =====================================================================

# --- Keep only products that have a category --------------------------

# Remove products with no category, since they can't be compared.
G_sub = induced_subgraph(G, which(!is.na(V(G)$category)))

# Store the categories as a factor. Named cat_f instead of cat,
# because cat() is already a built-in R function.
cat_f = factor(V(G_sub)$category)


# --- Are products co-purchased within their own category? -------------

# Modularity again, but this time the groups are the real categories
# instead of Louvain's communities.
# Q_cat above 0 = products are bought with others from the same category
# more than you'd expect by chance.
# Compare it with Louvain's Q (0.90): if Q_cat is much smaller,
# categories explain only part of the co-purchasing structure.
Q_cat = modularity(G_sub, as.integer(cat_f))
Q_cat


# --- Is Q_cat more than chance? (permutation test) --------------------
# Not from the class notes; same idea as the Monte Carlo simulation in
# the 1-2 script. It answers the professor's request to evaluate
# community/category alignment statistically.

# Fix the seed so the p-value is the same every time.
set.seed(636)

# Shuffle the category labels randomly 1,000 times and compute Q each
# time. Shuffling keeps the number of Books, Music, etc. the same but
# breaks any real link between category and network position. This
# gives 1,000 values of Q you'd get by pure chance. Takes about 20 sec.
Q_null = replicate(1000, modularity(G_sub, sample(as.integer(cat_f))))

# Permutation p-value: the fraction of shuffled Q values at least as
# large as the real Q_cat. A result of 0 means none of the 1,000
# shuffles came close; report it as p < 0.001 (not p = 0).
mean(Q_null >= Q_cat)

