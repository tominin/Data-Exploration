#!/usr/bin/Rscript
library(ggplot2)
source("omic_functions.R")
library(org.Hs.eg.db)
library(clusterProfiler)
library(devEMF)
##allow script to run longer as it kept crashing from run time
options(timeout = max(1000, getOption("timeout")))
ss = read.table("files/sample_sheet.csv", header=TRUE, sep="\t")
##ss table/metadata needed for the functions
master_mvs = master_maker("not_scaled", "files/DE_Senes_MtD_vs_Senes.csv", "files/")
##make an inital pairwise master table to create a scaled em for other files to read in
em = master_mvs[,2:10]  ##2:10 columns are the expression values only (int)
em_scaled_list = em_scaled_maker(em, master_mvs)  #em_scaled_maker in omic_functions.R script just turns raw expression data into Z-score
em_scaled = em_scaled_list[[1]]  #em_scaled with ENSG symbol (ID)
em_symbols = em_scaled_list[[2]]  #em_scaled with symbol gene (name)
##make a scaled and non scaled of each pairwise data (6 total)
master_mvs_scaled = master_maker(em_scaled, "files/DE_Senes_MtD_vs_Senes.csv", "files/")
master_svp_scaled = master_maker(em_scaled, "files/DE_Senes_vs_Prolif.csv", "files/")
master_mvp_scaled = master_maker(em_scaled, "files/DE_Senes_MtD_vs_Prolif.csv", "files/")
master_svp = master_maker("not_scaled", "files/DE_Senes_vs_Prolif.csv", "files/")
master_mvp = master_maker("not_scaled", "files/DE_Senes_MtD_vs_Prolif.csv", "files/")

my_theme = make_theme()  #my personal ggplot theme
#If you want a scaled masters file from the em_scaled_maker run the master_maker again with the first argument as the em_scaled dataframe
joint_master = joint_master_maker("files/", em_scaled)  #this is the multivariative with all the p/p.adj/log2fold changes for each pairwise comparison

##volcano plots for all the pairwise tests
vol_ggp_svp = vol_maker(master_svp, 0.001, 2, "Volcano:Senescent vs Prolif", my_theme)  #master, p threshold, log2fold threshold, title of plot
save_plots(vol_ggp_svp, './vol_sen_vs_prolif.png')   #this saves the function as a png in path directory provided
vol_ggp_mvs = vol_maker(master_mvs, 0.001, 2, "Volcano:MtD Senescent vs Senescent", my_theme)
save_plots(vol_ggp_mvs, './vol_mtd_vs_sen.png')
vol_ggp_mvp = vol_maker(master_mvp, 0.001, 2, "Volcano:MtD Senescent vs Prolif", my_theme)
save_plots(vol_ggp_mvp, './vol_mtd_vs_prolif.png')

#ma plots for all the pairwise tests
ma_ggp_svp = ma_maker(master_svp, 0.001, 2, "MA:Senescent vs Prolif", my_theme)
save_plots(ma_ggp_svp, './ma_sen_vs_prolif.png')
ma_ggp_mvs = ma_maker(master_mvs, 0.001, 2, "MA:MtD Senescent vs Senescent", my_theme)
save_plots(ma_ggp_mvs, './ma_mtd_vs_sen.png')
ma_ggp_mvp = ma_maker(master_mvp, 0.001, 2, "MA:MtD Senescent vs Prolif", my_theme)
save_plots(ma_ggp_mvp, './ma_mtd_vs_prolif.png')

#pca and density plots for all the data, note that pca requires scaled data and density uses actual values
pca_ggp = pca_maker(master_svp_scaled, ss, my_theme)
save_plots(pca_ggp, './pca.png')
den_ggp = exp_density_maker(master_svp, ss, my_theme)
save_plots(den_ggp, './den.png')

##pairwise full analysis for senes vs prolif
sig_master_svp = subset(master_svp_scaled, sig == TRUE)  #keeps only significant genes
sig_master_svp = sig_master_svp[,2:7]   #only the int expression data
heat_ggp_svp = make_heatmap(sig_master_svp, ss, "false", "Heatmap:Senescent vs Prolif")  #false argument is used to allow user to either cluster by genes/sample_group false is by genes
save_plots(heat_ggp_svp[[1]], './heatmap_sen_vs_prolif.png')
svp_candidate_genes = row.names(master_svp_scaled[1:8,])  #returns the 8 most signifcant genes names
multi_box_ggp_svp = make_multi_boxplot(svp_candidate_genes, master_svp_scaled, ss, my_theme, "BoxPlot:Most Significant Senescent vs Prolif Genes")   #plots the most significant genes in a multi boxplot
save_plots(multi_box_ggp_svp, './multi_boxplot_sen_vs_prolif.png')
ora_svp = ora_pathway(sig_master_svp, org.Hs.eg.db, "BP", 1, "True", my_theme)   #ora for all the significant genes in the pairwise comparison
save_plots(ora_svp[[1]], './ora_sen_vs_prolif_pairwise.png')


##pairwise full analysis for mtd senes vs senes
##follows logic of above
sig_master_mvs = subset(master_mvs_scaled, sig == TRUE)
sig_master_mvs = sig_master_mvs[,5:10]
heat_ggp_mvs = make_heatmap(sig_master_mvs, ss, "false", "Heatmap:MtD Senescent vs Senescent")
save_plots(heat_ggp_mvs[[1]], './heatmap_mtd_vs_sen.png')
mvs_candidate_genes = row.names(master_mvs_scaled[1:8,])
multi_box_ggp_mvs = make_multi_boxplot(mvs_candidate_genes, master_mvs_scaled, ss, my_theme, "BoxPlot:Most Significant MtD Senescent vs Senescent Genes")
save_plots(multi_box_ggp_mvs, './multi_boxplot_mtd_vs_sen.png')
ora_mvs = ora_pathway(sig_master_mvs, org.Hs.eg.db, "BP", 1, "True", my_theme)
save_plots(ora_mvs[[1]], './ora_mtd_vs_sen_pairwise.png')

##pairwise full analysis for mtd senes vs prolif
##follows logic of above
sig_master_mvp = subset(master_mvp_scaled, sig==TRUE)
sig_master_mvp = sig_master_mvp[, c(2:4, 8:10)]
heat_ggp_mvp = make_heatmap(sig_master_mvp, ss, "false", "Heatmap:MtD Senescent vs Prolif")
save_plots(heat_ggp_mvp[[1]], './heatmap_mtd_vs_prolif.png')
mvp_candidate_genes = row.names(master_mvp_scaled[1:8,])
multi_box_ggp_mvp = make_multi_boxplot(mvp_candidate_genes, master_mvp_scaled, ss, my_theme, "BoxPlot:Most Significant MtD Senescent vs Prolif Genes")
save_plots(multi_box_ggp_mvp, './multi_boxplot_mtd_vs_prolif.png')
ora_mvp = ora_pathway(sig_master_mvp, org.Hs.eg.db, "BP", 1, "True", my_theme)
save_plots(ora_mvp[[1]], './ora_mtd_vs_prolif_pairwise.png')

#SCATTERPLOTS
scatter_pvs_pvm = ggplot(joint_master, aes(x=log2fold.pvs, y=log2fold.pvm)) + geom_point()
scatter_pvs_pvm
scatter_pvs_svm = ggplot(joint_master, aes(x=log2fold.pvs, y=log2fold.svm)) + geom_point()
scatter_pvs_svm
scatter_pvm_svm = ggplot(joint_master, aes(x=log2fold.pvm, y=log2fold.svm)) + geom_point()
scatter_pvm_svm

##MULTIVARIATIVE ANALYSIS BELOW!!!

##this is a subset to get any instance in the dataframe which has any signifcane to create a heat map for the full data set
sig_master = subset(joint_master, (sig.pvs == TRUE) | (sig.pvm == TRUE) | (sig.svm == TRUE))
sig_master = sig_master[,2:10]  ##only numeric rows of expression
heat_sig_ggp = make_heatmap(sig_master, ss, "false", "Heatmap:Multivariative")
save_plots(heat_sig_ggp[[1]], './heatmap_multivariative.png')
save_plots(heat_sig_ggp[[2]], './heatmap_rug.png')   #rug kept for the first heatmap only
senes_ora_ggps = ora_pathway(sig_master, org.Hs.eg.db, "BP", 1, "True", my_theme)
save_plots(senes_ora_ggps[[1]], './ora_multivariative.png')

##first signature is genes that go up from prolif to senes and then up again from senes to mtd senes
signature_up_all = subset(joint_master, (sig.pvs == TRUE & log2fold.pvs > 0) & (sig.svm == TRUE & log2fold.svm > 0))
signature_up = signature_up_all[,2:10]
heat_ggps1 = make_heatmap(signature_up, ss, "false", "Heatmap:Signature1")
save_plots(heat_ggps1[[1]], './heatmap_signature1.png')
metagene_ggp1 = make_metagene_boxplot(signature_up, my_theme)   #metagene is just the mean of all genes in the subset for the different sample groups
save_plots(metagene_ggp1, './metadata_signature1.png')
multi_boxplot1 = make_multi_boxplot(row.names(signature_up_all[1:9,]), signature_up_all, ss, my_theme, "BoxPlot:Signature1")
save_plots(multi_boxplot1, './multi_boxplot_signature1.png')
#no ora result, returns error and stops programme so is commented out, if there was an asnwer just uncomment it
#ora_up_all = ora_pathway(signature_up, org.Hs.eg.db, "BP", 1, "True", my_theme)
#save_plots(ora_up_all[[1]], './ora_signature1.png')

##second signature
signature_up_sen_down_m = subset(joint_master, (sig.pvs == TRUE & log2fold.pvs > 0) & (sig.pvm == TRUE & log2fold.pvm > 0))
signature_up_sen_down_m2 = signature_up_sen_down_m[,2:10]
heat_ggps2 = make_heatmap(signature_up_sen_down_m2, ss, "false", "Heatmap:Signature2")
save_plots(heat_ggps2[[1]], './heatmap_signature2.png')
metagene_ggp2 = make_metagene_boxplot(signature_up_sen_down_m2, my_theme)
save_plots(metagene_ggp2, './metadata_signature2.png')
multi_boxplot2 = make_multi_boxplot(row.names(signature_up_sen_down_m[1:9,]), signature_up_sen_down_m, ss, my_theme, "BoxPlot:Signature2")
save_plots(multi_boxplot2, './multi_boxplot_signature2.png')
ora_up_sen_down_m = ora_pathway(signature_up_sen_down_m2,org.Hs.eg.db,"BP", 1,"True", my_theme)
save_plots(ora_up_sen_down_m[[1]], './ora_signature2.png')

##third signature
signature_up_sen_stagnate = subset(joint_master, (sig.pvs == TRUE & log2fold.pvs > 0) & (sig.svm == FALSE))
signature_up_sen_stagnate = signature_up_sen_stagnate[,2:10]
heat_ggps3 = make_heatmap(signature_up_sen_stagnate, ss, "false", "Heatmap:Signature3")
save_plots(heat_ggps3[[1]], './heatmap_signature3.png')
metagene_ggp3 = make_metagene_boxplot(signature_up_sen_stagnate, my_theme)
save_plots(metagene_ggp3, './metadata_signature3.png')
multi_boxplot3 = make_multi_boxplot(row.names(signature_up_sen_stagnate[1:9,]), signature_up_sen_stagnate, ss, my_theme, "BoxPlot:Signature3")
save_plots(multi_boxplot3, './multi_boxplot_signature3.png')
ora_up_stagnate = ora_pathway(signature_up_sen_stagnate, org.Hs.eg.db,"BP", 1,"True", my_theme)
save_plots(ora_up_stagnate[[1]], './ora_signature3.png')

##forth signature
signature_down_all = subset(joint_master, (sig.pvs == TRUE & log2fold.pvs < 0) & (sig.svm == TRUE & log2fold.svm < 0))
signature_down_all = signature_down_all[,2:10]
heat_ggps4 = make_heatmap(signature_down_all, ss, "false", "Heatmap:Signature4")
save_plots(heat_ggps4[[1]], './heatmap_signature4.png')
metagene_ggp4 = make_metagene_boxplot(signature_down_all, my_theme)
save_plots(metagene_ggp4, './metadata_signature4.png')
multi_boxplot4 = make_multi_boxplot(row.names(signature_down_all), signature_down_all, ss, my_theme, "BoxPlot:Signature4")
save_plots(multi_boxplot4, './multi_boxplot_signature4.png')

##fifth signature
signature_down_sen_up_m = subset(joint_master, (sig.pvs == TRUE & log2fold.pvs < 0) & (sig.pvm == TRUE & log2fold.pvm < 0))
signature_down_sen_up_m2 = signature_down_sen_up_m[,2:10]
heat_ggps5 = make_heatmap(signature_down_sen_up_m2, ss, "false", "Heatmap:Signature5")
save_plots(heat_ggps5[[1]], './heatmap_signature5.png')
metagene_ggp5 = make_metagene_boxplot(signature_down_sen_up_m2, my_theme)
save_plots(metagene_ggp5, './metadata_signature5.png')
multi_boxplot5 = make_multi_boxplot(row.names(signature_down_sen_up_m[1:9,]), signature_down_sen_up_m, ss, my_theme, "BoxPlot:Signature5")
save_plots(multi_boxplot5, './multi_boxplot_signature5.png')
ora_down_sen_up_m = ora_pathway(signature_down_sen_up_m2, org.Hs.eg.db,"BP", 1,"True", my_theme)
save_plots(ora_down_sen_up_m[[1]], './ora_signature5.png')
###this data has no over represented pathways!!!!!
##ora_down_sen_up_m = ora_pathway(signature_down_sen_up_m2,org.Hs.eg.db,"BP",1,"True")
#ora_down_sen_up_m[[1]]
#ora_down_sen_up_m[[2]]
#ora_down_sen_up_m[[3]]
#ora_down_sen_up_m[[4]]

##sixth signature
signature_down_sen_stagnate = subset(joint_master, (sig.pvs == TRUE & log2fold.pvs < 0) & (sig.svm == FALSE))
signature_down_sen_stagnate = signature_down_sen_stagnate[,2:10]
heat_ggps6 = make_heatmap(signature_down_sen_stagnate, ss, "false", "Heatmap:Signature6")
save_plots(heat_ggps6[[1]], './heatmap_signature6.png')
metagene_ggp6 = make_metagene_boxplot(signature_down_sen_stagnate, my_theme)
save_plots(metagene_ggp6, './metadata_signature6.png')
multi_boxplot6 = make_multi_boxplot(row.names(signature_down_sen_stagnate[1:9,]), signature_down_sen_stagnate, ss, my_theme, "BoxPlot:Signature6")
save_plots(multi_boxplot6, './multi_boxplot_signature6.png')
ora_down_stagnate = ora_pathway(signature_down_sen_stagnate, org.Hs.eg.db,"BP", 1,"True", my_theme)
save_plots(ora_down_stagnate[[1]], './ora_signature6.png')

##seventh signature
signature_stagnate_up_mtd = subset(joint_master, (sig.pvs == FALSE) & (sig.svm == TRUE & log2fold.svm > 0) & (sig.pvm == TRUE & log2fold.pvm > 0))
signature_stagnate_up_mtd = signature_stagnate_up_mtd[,2:10]
heat_ggps7 = make_heatmap(signature_stagnate_up_mtd, ss, "false", "Heatmap:Signature7")
save_plots(heat_ggps7[[1]], './heatmap_signature7.png')
metagene_ggp7 = make_metagene_boxplot(signature_stagnate_up_mtd, my_theme)
save_plots(metagene_ggp7, './metadata_signature7.png')
multi_boxplot7 = make_multi_boxplot(row.names(signature_stagnate_up_mtd[1:9,]), signature_stagnate_up_mtd, ss, my_theme, "BoxPlot:Signature7")
save_plots(multi_boxplot7, './multi_boxplot_signature7.png')
ora_stagnate_up_mtd = ora_pathway(signature_stagnate_up_mtd, org.Hs.eg.db,"BP", 1,"True", my_theme)
save_plots(ora_stagnate_up_mtd[[1]], './ora_signature7.png')

##eigth signature
signature_stagnate_down_mtd = subset(joint_master, (sig.pvs == FALSE) & (sig.svm == TRUE & log2fold.svm < 0) & (sig.pvm == TRUE & log2fold.pvm < 0))
signature_stagnate_down_mtd = signature_stagnate_down_mtd[,2:10]
heat_ggps8 = make_heatmap(signature_stagnate_down_mtd, ss, "false", "Heatmap:Signature8")
save_plots(heat_ggps8[[1]], './heatmap_signature8.png')
metagene_ggp8 = make_metagene_boxplot(signature_stagnate_down_mtd, my_theme)
save_plots(metagene_ggp8, './metadata_signature8.png')
multi_boxplot8 = make_multi_boxplot(row.names(signature_stagnate_down_mtd[1:9,]), signature_stagnate_down_mtd, ss, my_theme, "BoxPlot:Signature8")
save_plots(multi_boxplot8, './multi_boxplot_signature8.png')
ora_stagnate_down_mtd = ora_pathway(signature_stagnate_down_mtd, org.Hs.eg.db,"BP", 1,"True", my_theme)
save_plots(ora_stagnate_down_mtd[[1]], './ora_signature8.png')


##Note that both the gcse and string pathway analysis are not used as the string is ridiculously disgusting and nothing can be inferred from it
##used ora instead of gcse as I personally do not trust gcse in biology and the results were stranger
#candidate_genes1 = ora_ggps[[5]]
#candidate_genes2 = gse_pathway(master, org.Hs.eg.db, "BP", 1, "True")
#string_pathway(candidate_genes1)
