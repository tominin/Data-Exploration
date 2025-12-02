#!/usr/bin/Rscript
##load in all libraries
library(ggplot2)
library(ggrepel)
library(eulerr)
library(reshape2)
library(amap)
library(STRINGdb)
#volcano making function
vol_maker = function(master, p_threshold, fold_threshold, my_title, my_theme=theme_bw())
{
##important to seperate the the upregualted and downregulated and non significant as this makes it easier to colour the 3 groups in ggplot
sig_upregulated = subset(master, p.adj < p_threshold & log2fold > fold_threshold)  #this subsets any genes who p value is greater than the entered threshold whilst the log2fold takes any that are positive and greater than the threshold
most_up = sig_upregulated[1:5,]  #takes the 5 most significantly upregulated genes
sig_downregulated = subset(master, p.adj < p_threshold & log2fold < -(fold_threshold))  #same as before but -log2fold threshold
most_down = sig_downregulated[1:5,]  #takes the 5 most significantly downregulated genes
vol_ggp = ggplot(master, aes(x=log2fold, y=mlog10p)) +  ##aes takes the column arguments of master log2fold and mlog10p, utilise the -log10(p) to allow for values < 1 to have a range of values to infinity like any larger than zero (division)
	geom_point(aes(color="a")) + #a asigns it to the first argument provided in the colour argument later, this is the non significant subset
	geom_point(data=sig_upregulated, aes(color="c")) +   #upregulated set as 3rd
	geom_point(data=sig_downregulated, aes(color="b")) +   #downregulated set as 2nd color argument
	labs(title=my_title, y="-log10p") +  ##changes title
	my_theme +  #use my theme
	#these are lines that give clearer visualisation of the threshold values given by the user
	geom_vline(xintercept=-(fold_threshold), linetype="dashed", color="grey", linewidth=0.5) +
	geom_vline(xintercept=fold_threshold, linetype="dashed", color="grey", linewidth=0.5) +
	geom_hline(yintercept=-log10(p_threshold), linetype="dashed", color="grey", linewidth=0.5) +
	#if you want to remove outliers can inlcude and edit this, didnt think it was required for assessment data
#	xlim(c(-15, 15)) +
#	ylim(c(0, 45)) +
	##geom_label_repel labels the 5 most signicant genes taht were previously set, this function does it without the labels overlapping so its clearer
	geom_label_repel(data=most_up, aes(label=row.names(most_up), color="c"), show.legend=FALSE) +
	geom_label_repel(data=most_down, aes(label=row.names(most_down), color="b"), show.legend=FALSE) +
	#scale colour manual assigns the alphabetical order set previously of each group to the following colurs and labels
	scale_color_manual(values = c("black", "blue", "red"), labels = c("Not sig", "Sig downregulated", "Sig upregulated")) +
	guides(color=guide_legend("Key"))
return (vol_ggp)
}

ma_maker = function(master, p_threshold, fold_threshold, my_title, my_theme=theme_bw())
{
##begins the same logic as volcano maker
sig_upregulated = subset(master, p.adj < p_threshold & log2fold > fold_threshold)
most_up = sig_upregulated[1:5,]
sig_downregulated = subset(master, p.adj < p_threshold & log2fold < -(fold_threshold))
most_down = sig_downregulated[1:5,]
##x and y axis is slightly different, take the log mean expression on x axis and the fold change as the y axis
ma_ggp = ggplot(master, aes(x=log10(mean_expression), y=log2fold)) +
	geom_point(aes(color="a")) +
	geom_point(data=sig_upregulated, aes(color="c")) +
	geom_point(data=sig_downregulated, aes(color="b")) +
	labs(title=my_title, x="log10 (mean expression)", y=expression('log'[2]*'fold change')) +
	my_theme +
	geom_hline(yintercept=fold_threshold, linetype="dashed", color="grey", linewidth=0.5) +
	geom_hline(yintercept=-(fold_threshold), linetype="dashed", color="grey", linewidth=0.5) +
#	ylim(c(-18, 18)) +
#	xlim(c(0, 6.5)) +
	geom_label_repel(data=most_up, aes(label=row.names(most_up), color="c"), show.legend=FALSE) +
	geom_label_repel(data=most_down, aes(label=row.names(most_down), color="b"), show.legend=FALSE) +
	scale_color_manual(values = c("black", "blue", "red"), labels = c("Not sig", "Sig downregulated", "Sig upregulated")) +
	guides(color=guide_legend("Key"))
return (ma_ggp)
}

#function for pca creation
pca_maker = function(master, ss, my_theme=theme_bw())
{
#remove any na valuess, to be safe
master = na.omit(master)
em_symbols = master[,as.vector(ss$SAMPLE)]
##takes the vector of sample names
##below 3 lines show the pca code, transforms into a pca matrix (mystery maths stuff)
pca = prcomp(t(em_symbols))
pca_coords = data.frame(pca$x)
vars = apply(pca$x, 2, var)
#this is the code to get the percentage of variation explained on the x/y label
prop_x = round(vars["PC1"]/sum(vars),4) * 100
prop_y = round(vars["PC2"]/sum(vars),4) * 100
x_axis_label = paste("PC1 ", "(",prop_x, "%)",sep="")
y_axis_label = paste("PC2 ", "(",prop_y, "%)",sep="")
pca_ggp = ggplot(data=pca_coords, aes(x=PC1, y=PC2, color=ss$SAMPLE_GROUP)) +   #pc1 and pc2 provide coordinates to plot for the points that are then used to create a scatterplot of the coordinates
       geom_point(shape=18, size=8) +
       scale_colour_manual(values=c("red", "blue", "green")) +
       guides(color=guide_legend("Key")) +
       geom_label_repel(aes(label=ss$SAMPLE), show.legend=FALSE) +
       my_theme +
       labs(title="PCA", x=x_axis_label, y=y_axis_label)
return (pca_ggp)
}

##density plots
exp_density_maker = function(master, ss, my_theme=theme_bw())
{
em_symbols = master[,as.vector(ss$SAMPLE)]
em.m = melt(em_symbols)
#melt into 3 columns value, sample group, sample
exp_den_ggp = ggplot(data=em.m, aes(x=log10(value), color=variable)) +  #variable == sample group
	geom_density(data=em.m, aes(color=variable), show.legend=FALSE, linewidth=0.5) +
	my_theme +
	labs(title="Expression Density for Samples", x="log10(Expression)") +
	facet_wrap(~variable, ncol=3) +  #facet wrap allows for the plotting of multiple plots on 1 png
	scale_colour_manual(values=c("red", "red", "red", "blue", "blue", "blue", "green", "green", "green"))  #hard coding the colours unfortunately!
return (exp_den_ggp)
}


save_plots = function(plot, path)   #saves plot to given path directory
{
png(path, height=1080, width=1080)
print (plot)
dev.off()  #important to dev.off after uploading as then will just overlap graphs!!
}

em_scaled_maker = function(em, master)
##creates 2 outputs of the same dataframe but one has the symbols one has the IDs as the row.names()
{
em_symbol = em
row.names(em) = master[, "ID"]
row.names(em_symbol) = row.names(master)
out = list()  #list to return complex item types
em_scaled = data.frame(t(scale(data.frame(t(em)))))   #scale the data (Z-scores) which reduces the effect of outliers on data  have to transpose the dataframe before scaling and then back again after
out[[1]] = em_scaled              
em_symbol_scaled = data.frame(t(scale(data.frame(t(em_symbol)))))
out[[2]] = em_symbol_scaled
return(out)
}

master_maker = function(choice1, differential_filepath, path="./")
{
##choices for scaled and not scaled if not scaled simply directly reads the EM from the path provided by user
if (any(choice1 == "not_scaled")){
	f_p = paste(c(path, "EM.csv"), collapse="")  #this code allows for the soft coding user to provide path to all files hopefully all stored in one place and then concatenate on the EM.csv ending
	em = read.table(f_p, header=TRUE, row.names=1, sep="\t")
} else {
	em = choice1
}
annotations = read.table(paste(c(path, "Human_Background_GRCh38.p13.csv"), collapse=""), header=TRUE, row.names=1, sep="\t")
de = read.table(differential_filepath, header=TRUE, row.names=1, sep="\t")
names(annotations) = c("name", "chromosome", "start", "stop", "type") #relabels the em file into a more user friendly column names
merged_temp = merge(em, annotations, by.x=0, by.y=0) #merge on ID
master = merge(merged_temp, de, by.x=1, by.y=0) #merge on ID
row.names(master) = master[,"name"] #changes the instance key to the gene symbol
names(master)[1] = "ID"  #relabel column 1 to ID
master = master[, -11] #removes the redundant symbol column
master = master[order(master[,"p.adj"], decreasing=FALSE),]  #sorts by most p.adj significant to least
master$mean_expression = rowMeans(master[,2:10])  #gets the mean for each gene
master$mlog10p = -log10(master[, "p.adj"]) 
master$sig = as.factor(master[,"p.adj"] < 0.001 & abs(master[,"log2fold"]) > 2.0)  #creates a column whether a gene has significant change from differential table
return (master)
}

joint_master_maker = function(path, em)
{
#puts all the differential data for all possible comparative values together in one table for easier manipulation
de_s_vs_p = read.table(paste(c(path, "DE_Senes_vs_Prolif.csv"), collapse=""), header=TRUE, row.names=1, sep="\t")
de_s_vs_p$sig = factor(abs(de_s_vs_p$log2fold) > 2.0 & de_s_vs_p$p.adj < 0.001)
de_m_vs_s = read.table(paste(c(path, "DE_Senes_MtD_vs_Senes.csv"), collapse=""), header=TRUE, row.names=1, sep="\t")
de_m_vs_s$sig = factor(abs(de_m_vs_s$log2fold) > 2.0 & de_m_vs_s$p.adj < 0.001)
de_m_vs_p = read.table(paste(c(path, "DE_Senes_MtD_vs_Prolif.csv"), collapse=""), header=TRUE, row.names=1, sep="\t")                                                            
de_m_vs_p$sig = factor(abs(de_m_vs_p$log2fold) > 2.0 & de_m_vs_p$p.adj < 0.001)
colnames(de_m_vs_p) = paste(colnames(de_m_vs_p), ".pvm", sep="")  #alters the colnames to allow for easy discrepency between the 3 differential
annotations = read.table(paste(c(path, "Human_Background_GRCh38.p13.csv"), collapse=""), header=TRUE, row.names=1, sep="\t")
names(annotations) = c("name", "chromosome", "start", "stop", "type")
merged_temp = merge(em, annotations, by.x=0, by.y=0)
merged_de_temp = merge(de_s_vs_p, de_m_vs_s, by.x=0, by.y=0, suffixes=c(".pvs", ".svm"))  #suffix important to cahnge
merged_de = merge(merged_de_temp, de_m_vs_p, by.x=1, by.y=0)
master = merge(merged_temp, merged_de, by.x=1, by.y=1)
row.names(master) = master[,"name"]
master = master[,-11]
names(master)[1] = "ID"
return (master)
}


make_boxplot = function(gene, master, ss, my_theme=theme_bw())
{
##creates boxplot for a single gene
gene_master = master[gene,]
gene_master = gene_master[,as.vector(ss$SAMPLE)]
gene_master = data.frame(t(gene_master))
gene_master$sample_group = ss$SAMPLE_GROUP
names(gene_master) = c("expression", "sample_group")
ggp = ggplot(data=gene_master, aes(x=sample_group, y=expression, color=sample_group)) +
	geom_violin(width=0.5, alpha=0.5, trim=TRUE, show.legend=TRUE) +
	my_theme +
	geom_jitter(width=0.1, colour="black") +
	guides(color=guide_legend("Key")) +
	scale_color_manual(values = c("red", "blue", "green"), labels = c("Prolif", "Senes", "Senes_MtD")) +
	labs(x="sample group", title=paste(c(gene, "BoxPlot"), collapse=" ")) 
return (ggp)
}

make_multi_boxplot = function(candidate_genes, master, ss, my_theme=theme_bw(), my_title="")
{
##creates a boxplot for a list of genes (candidate genes)
gene_data = master[candidate_genes,] #subsets master to only rows from candiadte gens
gene_data = gene_data[,as.vector(ss$SAMPLE)]
gene_data = data.frame(t(gene_data)) #transpose table
gene_data$sample_group = ss$SAMPLE_GROUP
gene_data$sample_group = factor(gene_data$sample_group, levels=c("Prolif", "Senes_MtD", "Senes"))
gene_data.m = melt(gene_data, id.vars="sample_group")  #id.vars explicitly tells the table to use the sample_group as an explanatory variable using the logic of tidydata to melt the dataframe to a long format this means it is multiplied for every value answer
col_num = length(unique(gene_data.m$sample_group))
#ggp = ggplot(data=gene_data.m, aes(x=sample_group, y=value, color=sample_group)) +
ggp = ggplot(data=gene_data.m, aes(x=variable, y=value, color=sample_group)) +
	geom_boxplot() +
	my_theme +
	theme(axis.text.x = element_text(angle=45, hjust=1), legend.position = "none") +
#	facet_wrap(~variable, ncol=col_num) +
	#facet wrap argument uncommented but if you want to have each gene in their own sub plot you can uncomment it just personally prefer the long format of genes
	labs(y="expression (Z-score)", x="sample group", title=my_title)
return (ggp)
}

make_heatmap = function(em_sig, ss, choice="false", my_title)
{
#em_sig = na.omit(em_sig)
#em_sig = em_sig[1:100,]
if (choice == "true"){
	em_sig = data.frame(t(em_sig))
}
em_sig.m = as.matrix(em_sig)
y.dist = Dist(em_sig.m, method="spearman")  #uses spearman statistical of how close two means are from each other and joins the closest means based on these scores
y.cluster = hclust(y.dist, method="average")
y.dd = as.dendrogram(y.cluster)  #dendrogram groups genes with close expression values together so that they are closer in the heatmap to create a clearer pattern of expression for the user
y.dd.reorder = reorder(y.dd,0,FUN="average")  #uses average distance of how to reorder the dendrogram when one gene has to be moved
y.order = order.dendrogram(y.dd.reorder)
hm.matrix_clustered = em_sig.m[y.order,]
hm.matrix = melt(hm.matrix_clustered)
colours = c("black", "purple", "yellow", "white")  #black least expressed to whiet
rug_colours = c("red", "blue", "green")  #rug for the sample groups
groups_data = as.matrix(as.numeric(as.factor(ss$SAMPLE_GROUP)))   #creates a matrix of scores with 1/2/3 depending on which sample group to tile plot for these scores
groups_data = melt(groups_data)
ggps = list()
ggps[[1]] = ggplot(data=hm.matrix, aes(x=Var2, y=Var1, fill=value)) +
	geom_tile() +
	scale_fill_gradientn(colours = colorRampPalette(colours)(100)) +
	ylab("") +
	xlab("") +
	labs(x="", y="", title=my_title) +
#	theme(axis.text.x = element_text(angle=45, hjust=1), legend.position = "none") +
	theme(axis.text.y = element_blank(), axis.ticks=element_blank(), legend.title = element_blank(), legend.spacing.x = unit(0.25, 'cm'), axis.text.x = element_text(angle=45, hjust=1))
ggps[[2]] = ggplot(groups_data, aes(x=Var1, y=Var2, fill=value)) +
	geom_tile() +
	scale_fill_gradientn(colours = rug_colours)
return (ggps)
##alter the choice of the xaxis display for genes/group clustering
}

make_theme = function()
{
##my theme, mainly changing font size and making a line around the table, not to much done
my_theme_lad = theme(
	plot.title = element_text(size=30),
	axis.text.x = element_text(size=20),
	axis.text.y = element_text(size=20),
	axis.title.x = element_text(size=25),
	axis.title.y = element_text(size=25),
	panel.background = element_rect(linetype = "solid", linewidth = 2),
	panel.border = element_rect(colour = "black", fill = NA, size = 1),
	plot.background = element_rect(),
	legend.background = element_rect(fill = "transparent", colour = "black"),
	legend.key = element_rect(colour = "white")
)
return (my_theme_lad)
}

ora_pathway = function(sig_genes, organism.db, ont_type, which_gene_set=1, return_candidate_genes="False", my_theme=theme_bw())
{
sig_genes_names = row.names(sig_genes)
##change from european to american id names as ora function uses american ids
sig_genes_entrez = bitr(sig_genes_names, fromType = "SYMBOL",toType = "ENTREZID", OrgDb = organism.db)
#looks for enriched what has the over proportion of genes compared to random chance in the gene set
ora_results = enrichGO(gene = sig_genes_entrez$ENTREZID, OrgDb = organism.db, readable = T, ont = ont_type, pvalueCutoff = 0.05, qvalueCutoff = 0.10)
gene_sets = ora_results$geneID
description = ora_results$Description
p.adj = ora_results$p.adjust
ora_results_table = data.frame(cbind(gene_sets, p.adj))
##1st column has the list of genes we want out, which gene set determines what rows
enriched_gene_set = as.character(ora_results_table[which_gene_set,1])
#returns string of genes seperated by /
candidate_genes = unlist(strsplit(enriched_gene_set, "/"))
ggps = list()
ggps[[1]] = barplot(ora_results, showCategory=10) + my_theme  #boxplot ora
ggps[[2]] = dotplot(ora_results, showCategory=10)   #dot plot ora 
ggps[[3]] = goplot(ora_results, showCategory=10)     #these next two plots are just clustering graphs
ggps[[4]] = cnetplot(ora_results, categorySize="pvalue")
if (return_candidate_genes=="True") {   #if user wants to return the candidate genes of the genes in the gene_pathway they can call this argument and 5th item in list will be candiate genes list
	ggps[[5]] = candidate_genes }
return (ggps)
}

gse_pathway = function(master, organism.db, ont_type, which_gene_set=1, return_candidate_genes="False", string_graph="False") ##which gene set is just which/how many of the gene-pathways do you want to analyse default is just the most significant gene-set pathway
{
gsea_input = master$log2fold
names(gsea_input) = row.names(master)
gsea_input = na.omit(gsea_input)
gsea_input = sort(gsea_input, decreasing = TRUE)
gse_results = gseGO(geneList = gsea_input,
	ont = ont_type,   #ont type is what type of pathway normally just use BP or Biological process as this is most informative in my opinion
	keyType = "SYMBOL",   #looks for american symbols
	nPerm = 10000,
	minGSSize = 3,
	maxGSSize = 800,
	pvalueCutoff = 0.05,
	verbose = TRUE,
	OrgDb = organism.db,
	pAdjustMethod = "none")
description = gse_results$core_enrichment
p.adj = gse_results$p.adjust
gse_results_table = data.frame(cbind(description, p.adj))  #table of description and the p values
enriched_gene_set = as.character(gse_results_table[which_gene_set,1])
candidate_genes = unlist(strsplit(enriched_gene_set, "/"))
if (return_candidate_genes == "True") {    #returns the candaite genes, these can then be put into the string pathway function to get the graph of clustering.
	return (candidate_genes) }
}

string_pathway = function(candidate_genes, species_score=9606)   #string pathway default 9606 is for human
{
candidate_genes_table = data.frame(candidate_genes)  ##takes a list of candidate genes and makes a table
names(candidate_genes_table) = "gene"
string_db = STRINGdb$new(version="11.5",species=species_score,score_threshold=200,network_type="full",input_directory="")  ##uses stringdb to get the score for genes
string_mapped = string_db$map(candidate_genes_table, "gene", removeUnmappedRows = TRUE )
string_db$plot_network(string_mapped)  ##creates string plot this wasnt used in assessment as it was disgusting to look at no biological senese could be made of it
}

make_metagene_boxplot = function(sig_gene_df, my_theme=theme_bw())
{
metagene = data.frame(colMeans(sig_gene_df))  ##gets the mean for each sample for the subset of genes
ggp = ggplot(data=metagene, aes(x=row.names(metagene), y=colMeans.sig_gene_df.)) +   #plots sample against mean of sample
	geom_boxplot() +
	labs(x="sample", y="expression (Z-score)", title="Meta Expression BoxPlot") +  #uses Z-score
	my_theme +
	theme(axis.text.x = element_text(angle=45, hjust=1))  #adjusts the x-axis labels so they dont overlap, is nicer to look at
return(ggp)
}

