####################################################
## Gene expression around fusions in Microtus sp  ##
##                Date: Dec. 2026                 ##
##                  Heitzmann, L.                 ##
##    email: louise.heitzmann[at]gmail.com        ##
####################################################

# clean workspace
rm(list=ls())

# load packages
library(GenomicRanges)
library(ggpubr)
library(stringr)
library(tidyr)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(plyr)
library(reshape2)

setwd('./')


#####################################################################################
### PART 1 : COMPARISON OF ORTHOLOGS EXPRESSION IN FUSION /UNFUSED MATCHING ENDS ####
#####################################################################################


# 1. Annotation files for all species ####

annotation_mica<-read.csv("./annotation_MICA.csv",row.names = 1)
colnames(annotation_mica)[c(1,18)]<-c('seqnames','chr_mica')
annotation_milo<-read.csv("./annotation_MILO.csv",row.names = 1)
colnames(annotation_milo)[c(1,18)]<-c('seqnames','chr_milo')
annotation_mimo<-read.csv("./annotation_MIMO.csv",row.names = 1)
colnames(annotation_mimo)[c(1,18)]<-c('seqnames','chr_mimo')
annotation_mioc<-read.csv("./annotation_MIOC.csv",row.names = 1)
colnames(annotation_mioc)[c(1,18)]<-c('seqnames','chr_mioc')
annotation_mior<-read.csv("./annotation_MIOR.csv",row.names = 1)
colnames(annotation_mior)[c(1,18)]<-c('seqnames','chr_mior')
annotation_mipe<-read.csv('./annotation_MIPE.csv',row.names = 1)
colnames(annotation_mipe)[c(1,18)]<-c('seqnames','chr_mipe')

#  load  fusion coordinates file
fus<-read.csv('./gene_fusion_coordinates_final-v3.csv',sep = ",")
# 2. Intersect  genes coordinates and fusion/unfused matching coordinates ####
## Microtus californicus ####
fus_mica<-fus[fus$species%in%c('Californicus'),]
annotation_mica$tokeep<-NA
annotation_mica$fusion_ID<-NA
annotation_mica$fusion_match<-NA


genes <- GRanges(
  seqnames = annotation_mica$seqnames,
  ranges = IRanges(
    start = annotation_mica$start,
    end = annotation_mica$end
  )
)

fusion <- GRanges(
  seqnames = fus_mica$scaffold,
  ranges = IRanges(
    start = fus_mica$start,
    end = fus_mica$end,
    id=fus_mica$fusion_id,
    match=fus_mica$matches_known_fusion
  )
)

hits <- findOverlaps(genes, fusion)


annotation_mica$tokeep[queryHits(hits)] <-
  fus_mica$Type[subjectHits(hits)]

annotation_mica$fusion_ID[queryHits(hits)] <-
  fus_mica$fusion_id[subjectHits(hits)]

annotation_mica$fusion_match[queryHits(hits)] <-
  fus_mica$matches_known_fusion[subjectHits(hits)]


#filer annotation to keep genes in Fusion/matching unfused ends
keep_mica<-annotation_mica[annotation_mica$tokeep%in%c('Fusion','Unfused'),c(1:3,10,11,17:21)]


## Microtus longicaudus ####

fus_milo<-fus[fus$species%in%c('Longicaudus'),]

annotation_milo$tokeep<-NA
annotation_milo$fusion_ID<-NA
annotation_milo$fusion_match<-NA
# Intersect  genes coordinates and fusion/unfused matching coordinates
genes <- GRanges(
  seqnames = annotation_milo$seqnames,
  ranges = IRanges(
    start = annotation_milo$start,
    end = annotation_milo$end
  )
)

fusion <- GRanges(
  seqnames = fus_milo$scaffold,
  ranges = IRanges(
    start = fus_milo$start,
    end = fus_milo$end,
    id=fus_milo$fusion_id,
    match=fus_milo$matches_known_fusion
  )
)

hits <- findOverlaps(genes, fusion)


annotation_milo$tokeep[queryHits(hits)] <-
  fus_milo$Type[subjectHits(hits)]

annotation_milo$fusion_ID[queryHits(hits)] <-
  fus_milo$fusion_id[subjectHits(hits)]

annotation_milo$fusion_match[queryHits(hits)] <-
  fus_milo$matches_known_fusion[subjectHits(hits)]
#filer annotation to keep genes in Fusion/matching unfused ends
keep_milo<-annotation_milo[annotation_milo$tokeep%in%c('Fusion','Unfused'),c(1:3,10,11,17:21)]


## Microtus montanus ####

fus_mimo<-fus[fus$species%in%c('Montanus'),]

annotation_mimo$tokeep<-NA
annotation_mimo$fusion_ID<-NA
annotation_mimo$fusion_match<-NA

# Intersect  genes coordinates and fusion/unfused matching coordinates
genes <- GRanges(
  seqnames = annotation_mimo$seqnames,
  ranges = IRanges(
    start = annotation_mimo$start,
    end = annotation_mimo$end
  )
)

fusion <- GRanges(
  seqnames = fus_mimo$scaffold,
  ranges = IRanges(
    start = fus_mimo$start,
    end = fus_mimo$end,
    id=fus_mimo$fusion_id,
    match=fus_mimo$matches_known_fusion
  )
)

hits <- findOverlaps(genes, fusion)


annotation_mimo$tokeep[queryHits(hits)] <-
  fus_mimo$Type[subjectHits(hits)]

annotation_mimo$fusion_ID[queryHits(hits)] <-
  fus_mimo$fusion_id[subjectHits(hits)]

annotation_mimo$fusion_match[queryHits(hits)] <-
  fus_mimo$matches_known_fusion[subjectHits(hits)]

#filer annotation to keep genes in Fusion/matching unfused ends
keep_mimo<-annotation_mimo[annotation_mimo$tokeep%in%c('Fusion','Unfused'),c(1:3,10,11,17:21)]


## Microtus ochrogaster ####
fus_mioc<-fus[fus$species%in%c('Ochrogaster'),]

annotation_mioc$tokeep<-NA
annotation_mioc$fusion_ID<-NA
annotation_mioc$fusion_match<-NA

# Intersect  genes coordinates and fusion/unfused matching coordinates
genes <- GRanges(
  seqnames = annotation_mioc$seqnames,
  ranges = IRanges(
    start = annotation_mioc$start,
    end = annotation_mioc$end
  )
)

fusion <- GRanges(
  seqnames = fus_mioc$scaffold,
  ranges = IRanges(
    start = fus_mioc$start,
    end = fus_mioc$end,
    id=fus_mioc$fusion_id,
    match=fus_mioc$matches_known_fusion
  )
)

hits <- findOverlaps(genes, fusion)


annotation_mioc$tokeep[queryHits(hits)] <-
  fus_mioc$Type[subjectHits(hits)]

annotation_mioc$fusion_ID[queryHits(hits)] <-
  fus_mioc$fusion_id[subjectHits(hits)]

annotation_mioc$fusion_match[queryHits(hits)] <-
  fus_mioc$matches_known_fusion[subjectHits(hits)]
#filer annotation to keep genes in Fusion/matching unfused ends
keep_mioc<-annotation_mioc[annotation_mioc$tokeep%in%c('Fusion','Unfused'),c(1:3,10,11,17:21)]

## Microtus oregoni ####
fus_mior<-fus[fus$species%in%c('Oregoni'),]

annotation_mior$tokeep<-NA
annotation_mior$fusion_ID<-NA
annotation_mior$fusion_match<-NA#annotation_mior$Type<-NA
# Intersect  genes coordinates and fusion/unfused matching coordinates
genes <- GRanges(
  seqnames = annotation_mior$seqnames,
  ranges = IRanges(
    start = annotation_mior$start,
    end = annotation_mior$end
  )
)

fusion <- GRanges(
  seqnames = fus_mior$scaffold,
  ranges = IRanges(
    start = fus_mior$start,
    end = fus_mior$end,
    id=fus_mior$fusion_id,
    match=fus_mior$matches_known_fusion
  )
)

hits <- findOverlaps(genes, fusion)


annotation_mior$tokeep[queryHits(hits)] <-
  fus_mior$Type[subjectHits(hits)]

annotation_mior$fusion_ID[queryHits(hits)] <-
  fus_mior$fusion_id[subjectHits(hits)]

annotation_mior$fusion_match[queryHits(hits)] <-
  fus_mior$matches_known_fusion[subjectHits(hits)]
#filer annotation to keep genes in Fusion/matching unfused ends
keep_mior<-annotation_mior[annotation_mior$tokeep%in%c('Fusion','Unfused'),c(1:3,10,11,17:21)]

## Microtus pennsylvanicus ####
fus_mipe<-fus[fus$species%in%c('Pennsylvanicus'),]
#keep_mipe<-c()
annotation_mipe$tokeep<-NA
annotation_mipe$fusion_ID<-NA
annotation_mipe$fusion_match<-NA

# Intersect  genes coordinates and fusion/unfused matching coordinates
genes <- GRanges(
  seqnames = annotation_mipe$seqnames,
  ranges = IRanges(
    start = annotation_mipe$start,
    end = annotation_mipe$end
  )
)

fusion <- GRanges(
  seqnames = fus_mipe$scaffold,
  ranges = IRanges(
    start = fus_mipe$start,
    end = fus_mipe$end,
    id=fus_mipe$fusion_id,
    match=fus_mipe$matches_known_fusion
  )
)

hits <- findOverlaps(genes, fusion)


annotation_mipe$tokeep[queryHits(hits)] <-
  fus_mipe$Type[subjectHits(hits)]

annotation_mipe$fusion_ID[queryHits(hits)] <-
  fus_mipe$fusion_id[subjectHits(hits)]

annotation_mipe$fusion_match[queryHits(hits)] <-
  fus_mipe$matches_known_fusion[subjectHits(hits)]
#filer annotation to keep genes in Fusion/matching unfused ends
keep_mipe<-annotation_mipe[annotation_mipe$tokeep%in%c('Fusion','Unfused'),c(1:3,10,11,17:21)]






## Merge all species  and add species info ####
keep_mica$sp<-'MICA'
keep_milo$sp<-'MILO'
keep_mimo$sp<-'MIMO'
keep_mioc$sp<-'MIOC'
keep_mior$sp<-'MIOR'
keep_mipe$sp<-'MIPE'
fusions_all<-rbind(keep_mica[-7],keep_milo[-7],keep_mimo[-7],
                   keep_mioc[-7],keep_mior[-7],keep_mipe[-7] )


fusions_all$sp<-factor(fusions_all$sp,levels = c('MICA','MILO','MIMO','MIOC','MIOR','MIPE'))

# add missing sp for each gene present in at least one fusion in a given species (to have full rank)--> get orthologs in species without fusion/unfused matching ends
all <- fusions_all %>% expand(sp, gene_name) 
exp_fusions<-fusions_all %>% right_join(all)



# Merge for each species fusions files with rest of annotation to retrieve gene_id and match scaff for all orthologs

mica_fus<-merge(exp_fusions[exp_fusions$sp%in%'MICA',-c(4)], annotation_mica[c(1:3,10,11)],by=c('seqnames','start','end','gene_name'),all = T)
mica_fus$sp<-'MICA'
milo_fus<-merge(exp_fusions[exp_fusions$sp%in%'MILO',-c(4)], annotation_milo[c(1:3,10,11)],by=c('seqnames','start','end','gene_name'),all=T)
milo_fus$sp<-'MILO'
mimo_fus<-merge(exp_fusions[exp_fusions$sp%in%'MIMO',-c(4)], annotation_mimo[c(1:3,10,11)],by=c('seqnames','start','end','gene_name'),all=T)
mimo_fus$sp<-'MIMO'
mioc_fus<-merge(exp_fusions[exp_fusions$sp%in%'MIOC',-c(4)], annotation_mioc[c(1:3,10,11)],by=c('seqnames','start','end','gene_name'),all=T)
mioc_fus$sp<-'MIOC'
mior_fus<-merge(exp_fusions[exp_fusions$sp%in%'MIOR',-c(4)], annotation_mior[c(1:3,10,11)],by=c('seqnames','start','end','gene_name'),all=T)
mior_fus$sp<-'MIOR'
mipe_fus<-merge(exp_fusions[exp_fusions$sp%in%'MIPE',-c(4)], annotation_mipe[c(1:3,10,11)],by=c('seqnames','start','end','gene_name'),all=T)
mipe_fus$sp<-'MIPE'

# combine these files (all genes of interest)
exp_fusions2<-rbind(mica_fus,milo_fus,mimo_fus,mioc_fus,mior_fus,mipe_fus)

exp_fusions2[is.na(exp_fusions2$tokeep),]$tokeep<-'undefined' ## if gene excluded from fused or unfused coordinates, set as undefined
exp_fusions2<-exp_fusions2[!is.na(exp_fusions2$seqnames),] # remove gene_id for a given sp when it has not been annotated

# 4. load feature counts data ####

# Create a matrix of raw counts including all samples/sp.
FC_files<-read.delim('./FC_microtus_males.txt',stringsAsFactors = F, header = F)
countfiles<-FC_files[,1]
counts<-lapply(countfiles,function(cf) {
  read.delim(cf,header =T, row.names = 1) [,c(2),drop=F]
})

names<-sort(Reduce(union, lapply(counts,rownames)))
raw_counts<-do.call(cbind, lapply(counts, function(x) x[names,drop=F]))
rownames(raw_counts)<-annot$gene_id

#write.csv(raw_counts,'./RC_microtus_males.csv')
#raw_counts<-read.csv('./RC_microtus_males.csv') #

# Change for each specific the column names of scaffolds so we can merge all annotation and identified orthologs with different gene IDs
colnames(annotation_mica)[c(1)]<-c('seqnames_mica')
colnames(annotation_milo)[c(1)]<-c('seqnames_milo')
colnames(annotation_mimo)[c(1)]<-c('seqnames_mimo')
colnames(annotation_mioc)[c(1)]<-c('seqnames_mioc')
colnames(annotation_mior)[c(1)]<-c('seqnames_mior')
colnames(annotation_mipe)[c(1)]<-c('seqnames_mipe')
annotation_merged<-merge(annotation_milo[c(1,10:11,18)],annotation_mica[c(1,10:11,18)],by=c('gene_id','gene_name'),all=T)
annotation_merged2<-merge(annotation_merged,annotation_mimo[c(1,10:11,18)],by=c('gene_id','gene_name'),all=T)
annotation_merged3<-merge(annotation_merged2,annotation_mioc[c(1,10:11,18)],by=c('gene_id','gene_name'),all=T)
annotation_merged4<-merge(annotation_merged3,annotation_mior[c(1,10:11,18)],by=c('gene_id','gene_name'),all=T)
annotation_merged5<-merge(annotation_merged4,annotation_mipe[c(1,10:11,18)],by=c('gene_id','gene_name'),all=T)
annot<-annotation_merged5
rownames(annot)<-annot$gene_id

#rownames(raw_counts)<-annot$gene_id #to do if load RC_microtus_males file instead of creating the matrix from scratch
#raw_counts<-raw_counts[-1] #to do if load RC_microtus_males file



# 5. Create the dgList ####
library(edgeR)
library(reshape2)
library(SCBN)
# Load sample info  sheet 
groups_all<-read.csv('groups_males.csv',header=T,sep='\t')
groups_all$sp<-substr(groups_all$sample,1,4) # add variable species
groups_all[groups_all$sp%in%c('CH01','CH00'),]$sp<-'MIOR' ##CH01 and CH00 samples belong to M. oregoni
group<-factor(paste(groups_all$sp,groups_all$tissue,sep='_')) # create a vector that include the species and tissue information that we will use to create the dgList and filter on gene expression
# genes are kept if expressed in at least one tissue of at least one species.

dgList <-DGEList(counts=raw_counts, samples=groups_all, genes=annot, group=group)
dgList<-calcNormFactors(dgList)
tokeep<-filterByExpr(dgList,)
dgList<-dgList[tokeep,]
dgList<-calcNormFactors(dgList)




# 6. PCA to check  ####

library(ggrepel)
pca_plot<-function(inputDgList,labels,color,shape,PC1,PC2) {
  dgList<-inputDgList
  pcavals<-log2(cpm(dgList$counts) + 0.1)
  
  pcavals_var <- pcavals[apply(pcavals, 1, function(x) length(unique(x)))>1,]
  pcavals_t<-t(pcavals_var)
  pcavals_m<-as.matrix(pcavals_t, scale=T)
  pca<- prcomp(pcavals_m)
  fraction_explained<-round((pca$sdev)^2/sum(pca$sdev^2),3)*100
  
  plotdata<-as.data.frame(pca$x)
  plotdata$label= dgList$samples[[labels]]
  plotdata[[color]]<-as.factor(dgList$samples[[color]])
  plotdata[[shape]]<-as.factor(dgList$samples[[shape]])
  pcaplot<-ggplot(plotdata, aes_string(PC1,PC2,color=color,shape=shape,label='label'))+ 
    geom_point(size=3)+
    geom_text_repel(size=3,segment.size = 0.1,nudge_y = 0.05, nudge_x = 0.05,point.padding = unit(0.5, 'lines'), force = 2, max.iter = 10000) + 
    scale_color_manual(values = c("#C275CB","#A736B3","#760080",'#86228F',"#4D0053",'#8B65DE','#6A40D4','#EED4FC','#AC8AE8', '#55389D')) + 
    
    xlab(label= paste0(PC1, " ","(",fraction_explained[1], '%',")")) + 
    ylab(label=paste0(PC2, " ","(",fraction_explained[2], '%',")"))
  
  variance<- pca$sdev^2                 # get the variance for each principle component.
  variance <- variance[1:(length(variance)-1)]     # Miss the last one because it's 0 and makes the plot look weird
  pev<-(cumsum(variance)/sum(variance))*100       # Calculate the cumulative variance explained by increasing numbers of principle components.
  plotdata <- data.frame(
    PC = c(1:length(pev)),
    pev = pev,
    type = 'scree'
  )
  
  origin_line <- data.frame(PC = c(0, 1), pev = c(0, pev[1]), type = 'orign')
  screeplot<-  ggplot(rbind(plotdata, origin_line), aes(PC, pev,color = type, linetype = type)) +
    geom_point(size = 3) + geom_path()  + scale_color_manual(values = c('black', 'grey'))+
    ylab('Cumulative variance explained (%)') + xlab('Principal component') + theme_bw() + theme(legend.position="none") + 
    theme ()
  
  list(
    pca = pca,
    pcaplot = pcaplot,
    screeplot  = screeplot
  )
  
}
pca_output<-pca_plot(dgList,labels='tissue',color = 'sp',shape='sp', 'PC1',"PC2")
pca_output$pcaplot




# 7. Counts normalized to CPM using effective library sizes and log transformed ####
cpm<-cpm(dgList,log=T,normalized.lib.sizes = T)
cpm_corr<-data.frame(limma::removeBatchEffect(cpm,batch=groups_all$batch,group = groups_all$sp)) # correct for batch effects
cpm_corr$gene_id<-rownames(cpm_corr)
#keep genes of interests for the present study 
cpm_filt<-cpm_corr[cpm_corr$gene_id%in%c(exp_fusions2$gene_id),] 
cpm_long<-melt(cpm_filt,id='gene_id',measure.vars = colnames(cpm_filt)[-488]) # transforming data frame to have cpm values in one variable only
cpm_long$sp<-substr(cpm_long$variable,1,4)
cpm_long[cpm_long$sp%in%c('CH01','CH00'),]$sp<-'MIOR'

# Summarize gene expression per sp and gene_id across tissues
cpm_sum<-ddply(cpm_long,.(gene_id,sp),summarize, mean_cpm=mean(value,na.rm=T))
#Merge with our fusion file data
cpm_sum_all<-merge(cpm_sum,exp_fusions2,by=c('gene_id','sp'),all=T)


# 8. Retrieve / fix orthologs ####
t1<-na.omit(annotation_mica[c(11,17)])
t2<-na.omit(annotation_milo[c(11,17)])
t3<-na.omit(annotation_mimo[c(11,17)])
t4<-na.omit(annotation_mioc[c(11,17)])
t5<-na.omit(annotation_mior[c(11,17)])
t6<-na.omit(annotation_mipe[c(11,17)])
gene_match<-rbind(t1,t2,t3,t4,t5,t6)
gene_match<-gene_match[!duplicated(gene_match),]

try<-merge(cpm_sum_all[-7],annot[1:2],by='gene_id',all.x=T)
try<-try[!is.na(try$seqnames),]
try<-merge(try[-7],gene_match,by='gene_name',all.x=T)


try[try$gene_id%in%c('LOC121434741','LOC121458919'),]$gene_name<-'LOC121458919'#'armadillo repeat-containing protein 10'
try[try$gene_id%in%c('LOC121458606','LOC121442594'),]$gene_name<-'LOC121442594' #'tsukushi, transcript variant X1'
try[try$gene_id%in%c('LOC121443309','LOC121458868'),]$gene_name<-'LOC121458868' #'unconventional myosin-VIIa-like, transcript variant X1'
try[try$gene_id%in%c('LOC121459006','LOC121449397'),]$gene_name<-'LOC121449397' #'trophoblast glycoprotein-like'
try[try$gene_id%in%c('LOC121459098','LOC121452014'),]$gene_name<-'LOC121452014' #'solute carrier organic anion transporter family member 2B1-like, transcript variant X1'
try[try$gene_id%in%c('LOC121434612','LOC121458608'),]$gene_name<-'LOC121458608' #'fibroleukin'
try[try$gene_id%in%c('LOC121458609','LOC121447603'),]$gene_name<-'LOC121447603' #'diacylglycerol O-acyltransferase 2'
try[try$gene_id%in%c('LOC121458647','LOC121434711'),]$gene_name<-'LOC121434711' #'dynein regulatory complex subunit 6-like'
try[try$gene_id%in%c('LOC121458740','LOC121438835'),]$gene_name<-'LOC121438835' #'remodeling and spacing factor 1-like'
try[try$gene_id%in%c('LOC121458766','LOC121434732'),]$gene_name<-'LOC121434732' #'lysine-specific demethylase RSBN1L-like'
try[try$gene_id%in%c('LOC121458879','LOC121434721'),]$gene_name<-'LOC121434721' #'mitochondrial-processing peptidase subunit beta'
try[try$gene_id%in%c('LOC121458951','LOC121453539'),]$gene_name<-'LOC121434721' #'DNA polymerase delta subunit 3-like, transcript variant X1'
try[try$gene_id%in%c('LOC121459362','LOC121444181'),]$gene_name<-'LOC121444181' #'cyclic AMP-dependent transcription factor ATF-7, transcript variant X1'
try[try$gene_id%in%c('LOC121459652','Pfdn5'),]$gene_name<-'Pfdn5'
try[try$gene_id%in%c('LOC121459676','Itgb7'),]$gene_name<-'Itgb7'
try[try$gene_id%in%c('LOC121459906','LOC121444255'),]$gene_name<-'LOC121444255' #'transcription factor Sp7-like'
try[try$gene_id%in%c('Sp4_1','Sp4'),]$gene_name2<-'Sp4'
try[try$gene_id%in%c('LOC121458929','LOC121447182'),]$gene_name<-'LOC121447182' #'mitochondrial uncoupling protein 2-like'
try[try$gene_id%in%c('LOC121450658','LOC121459034'),]$gene_name<-'LOC121459034' #'sialidase-3-like'
try[try$gene_id%in%c('LOC121451576'),]$gene_name<-'Rpap2' #'Rpa2'
try[try$gene_id%in%c('LOC121433603','LOC121440972'),]$gene_name<-'LOC121433603' #'EVI5-like protein sialidase-3-like/ ecotropic viral integration site 5 protein-like, transcript variant X1'
try[try$gene_id%in%c('LOC121444158','Prr13'),]$gene_name<-'Prr13'#proline-rich protein 13-like, transcript variant X1
try[try$gene_id%in%c('LOC121444251','Map3k12'),]$gene_name<-'Map3k12' #mitogen-activated protein kinase kinase kinase 12-like, transcript variant X1
try[try$gene_id%in%c('LOC121443355','LOC121453685'),]$gene_name<-'LOC121453685' #'testosterone 17-beta-dehydrogenase 3-like'

try[is.na(try$gene_name2),]$gene_name2<-try[is.na(try$gene_name2),]$gene_name


# Add filtering variables
try$tokeep2<-NA  # gene must be present in a fusion at least in one species
try$tokeep3<-NA # at least 2 species included to compare prthologs
try$tokeep4<-NA #  at least 2 categories represented between fusion, unfused and undefined
try<-try[!is.na(try$mean_cpm),]
for(i in levels(as.factor(try$gene_name))){
  try[try$gene_name==i,]$tokeep3<-length(unique(try[try$gene_name==i,]$sp)) 
  try[try$gene_name==i,]$tokeep4<-length(unique(try[try$gene_name==i,]$tokeep))
}

for(i in levels(as.factor(try$gene_name2))){
  if(any(try[try$gene_name2==i,]$tokeep%in%'Fusion')){
    try[try$gene_name2==i,]$tokeep2<-'yes'
    
  }
}

# Check for orthologs with gene_id different when tokeep=1, meaning only one geneID found in one species, the others have a different geneID
##no need for tokeep3>1 because they will automatically be included 
genes_to_check<-try[try$tokeep!='undefined' & try$tokeep3==1,]$gene_name2
View(try[try$gene_name2%in%genes_to_check,]) # check manually on each annotation
#remaining either not expressed or completely absent =not annotated at all from other genomes ! All good.


#Now fix the genes highly ampliconic with multiple gene_ids, keep only those we are interested in : use first gene_name2 to be sure to get multicopy genes
try$tokeep5<-NA # to use for next loop =nb of species included per gene name2
for(i in levels(as.factor(try$gene_name2))){
  
  try[try$gene_name2==i,]$tokeep5<-length(try[try$gene_name2==i,]$sp)
  
  
}


try$tokeep6<-NA # lengths of gene name must match tokeep5
for(i in levels(as.factor(try$gene_name))){
  if(length(try[try$gene_name==i,]$gene_name)==any(try[try$gene_name==i,]$tokeep5)){
    try[try$gene_name==i,]$tokeep6<-'yes'
  }
  else{
    if(any(try[try$gene_name==i,]$tokeep%in%'Fusion')){
      try[try$gene_name==i,]$tokeep6<-'yes'
    }
    
  }
}


# Apply filters
df<-try[try$tokeep2%in%'yes' & try$tokeep3>1 & try$tokeep4>1 & try$tokeep6%in%'yes' ,]
# create a new variable "group" based on tokeep categories= fusion, unfused, undefined--> undefined will be split into either fusion and undefined based on gene coordinates
df$group<-df$tokeep 
fus_scaff<-fus[fus$Type%in%'Fusion',]$scaffold # scaff involved in fusion
unfus_scaff<-fus[fus$Type%in%'Unfused',]$scaffold # scaffold involving unfused ends
intersect(fus_scaff,unfus_scaff)# scaffold involved in both fused and unfused categories :
#"MntNHptg000002l"  "MntNHptg000003l"  "MntNHptg000024l"  "MntNHptg000026l"  "MntNHptg000033l" 
#"PennNHptg000013l" "PennNHptg000015l" "PennNHptg000017l" 
#"ptg000012l"  
#--> genes in these scaff that are undefined need to be distributed in either fusion or unfused based on their coordinates

df$group<-ifelse(df$tokeep%in%'undefined' & df$seqnames%in%fus_scaff,'Fusion',df$group)
df$group<-ifelse(df$tokeep%in%'undefined' & df$seqnames%in%fus_scaff & df$sp%in%'MIMO' & df$seqnames%in%'MntNHptg000002l' &
                   df$start> 119713123,'Unfused',
                 df$group)
df$group<-ifelse(df$tokeep%in%'undefined' & df$seqnames%in%fus_scaff & df$sp%in%'MIMO' & 
                   df$seqnames%in%'MntNHptg000003l' &
                   df$start> 101797604,'Unfused',
                 df$group)

df$group<-ifelse(df$tokeep%in%'undefined' & df$seqnames%in%fus_scaff & df$sp%in%'MIMO' &
                   df$seqnames%in%'MntNHptg000024l' &
                   df$start> 111858390,'Unfused',
                 df$group)

df$group<-ifelse(df$tokeep%in%'undefined' & df$seqnames%in%fus_scaff & df$sp%in%'MIMO' &
                   df$seqnames%in%'MntNHptg000026l' &
                   df$start< 35924432,'Unfused',
                 df$group)

df$group<-ifelse(df$tokeep%in%'undefined' & df$seqnames%in%fus_scaff & df$sp%in%'MIMO' &
                   df$seqnames%in%'MntNHptg000033l' &
                   df$start< 33778488,'Unfused',
                 df$group)

df$group<-ifelse(df$tokeep%in%'undefined' & df$seqnames%in%fus_scaff & df$sp%in%'MIMO' &
                   df$seqnames%in%'PennNHptg000013l' &
                   df$start< 31814238 & df$start>93402164,'Unfused',
                 df$group)

df$group<-ifelse(df$tokeep%in%'undefined' & df$seqnames%in%fus_scaff & df$sp%in%'MIMO' &
                   df$seqnames%in%'PennNHptg000015l' &
                   df$start> 110528242,'Unfused',
                 df$group)

df$group<-ifelse(df$tokeep%in%'undefined' & df$seqnames%in%fus_scaff & df$sp%in%'MIMO' &
                   df$seqnames%in%'PennNHptg000017l' &
                   df$start< 27689660 & df$start>93529866,'Unfused',
                 df$group)
df$group<-ifelse(df$tokeep%in%'undefined' & df$seqnames%in%fus_scaff & df$sp%in%'MIMO' &
                   df$seqnames%in%'ptg000012l' &
                   df$start> 84325685,'Unfused',
                 df$group)




df[df$group%in%'undefined',]$group<-'Unfused' # remained undefined can be safely called as unfused
df$group<-factor(df$group,levels=c('Unfused','Fusion'))

# 9. Graphs and statistical tests ####
# Plots for all orthologs  Fused / Unfused including undefined distributed in both test
png('Allspecies_fused_unfused+undefined.png',res=300,height=1000,width=1000)
ggboxplot(df,x='group',y='mean_cpm',legend='none',
          xlab=' ', ylab='Averaged logCPM',fill='group')+
  scale_fill_manual(values=c('lightgrey','darkmagenta'))
dev.off()

wilcox.test(df[df$group%in%'Fusion',]$mean_cpm,df[df$group%in%c('Unfused'),]$mean_cpm)


## Without undefined : only fusion / unfused, we need to re-apply filters 
df_filt<-df[df$tokeep%in%c('Fusion','Unfused'),]
df_filt$tokeep3<-NA # new filters to be sure at least two species (same as filters above on all data)
df_filt$tokeep4<-NA # new filters to be sure orthologs included represent both categories: fusion / unfused
for(i in levels(as.factor(df_filt$gene_name2))){
  
  df_filt[df_filt$gene_name2==i,]$tokeep3<-length(unique(df_filt[df_filt$gene_name2==i ,]$sp))
  df_filt[df_filt$gene_name2==i,]$tokeep4<-length(unique(df_filt[df_filt$gene_name2==i,]$tokeep))
}

df_filt<-df_filt[df_filt$tokeep3>1 & df_filt$tokeep4>1,]
df_filt$tokeep<-factor(df_filt$tokeep,levels=c('Unfused','Fusion'))


png('Allspecies_fused_unfused.png',res=300,height=1000,width=1000)
ggboxplot(df_filt,x='tokeep',y='mean_cpm',legend='none',
          xlab=' ', ylab='Averaged logCPM',fill='tokeep')+
  scale_fill_manual(values=c('lightgrey','darkmagenta'))
dev.off()
wilcox.test(df_filt[df_filt$tokeep%in%'Fusion',]$mean_cpm,df_filt[df_filt$tokeep%in%c('Unfused'),]$mean_cpm)

# sample size per category 
length(unique(df_filt[df_filt$tokeep%in%'Unfused',]$gene_name2))
length(unique(df_filt[df_filt$tokeep%in%'Fusion',]$gene_name2))
length(unique(df[df$group%in%'Unfused',]$gene_name2))
length(unique(df[df$group%in%'Fusion',]$gene_name2))



############################################################################
### PART 2 : EXPRESSION ALONG THE CHROMOSOMES AND AROUND FUSION POINTS  ####
############################################################################

# M. californicus ####
#Subset dgList object to get only californicus --> filter out lowly expressed genes and normalized library again
dgList_mica<-dgList[,1:98]
dgList_mica$samples<-droplevels(dgList_mica$samples)
dgList_mica<-calcNormFactors(dgList_mica)
tokeep<-filterByExpr(dgList_mica,)
dgList_mica<-dgList_mica[tokeep,]
dgList_mica<-calcNormFactors(dgList_mica)


# Normalize read counts
cpm_mica<-data.frame(cpm(dgList_mica,normalized.lib.sizes=T)) #no log transformation for visual purposes !
cpm_mica$gene_id<-rownames(cpm_mica)
cpm_mica_merge<-merge(annotation_mica[c(1:3,10)],cpm_mica,by='gene_id') # merge with annotatin
cpm_mica_filt<-cpm_mica_merge[cpm_mica_merge$seqnames_mica%in%c('CalNHptg000013l'),] # keep scaffold involving the fusion

cpm_mica_filt_inv<-melt(cpm_mica_filt,id=c('seqnames_mica','gene_id','start','end'),measure.vars = colnames(cpm_mica_filt)[5:102]) 
cpm_mica_sum<-ddply(cpm_mica_filt_inv,.(seqnames_mica,gene_id,start,end),summarize, mean_cpm=mean(value,na.rm=T)) # summarize expression across sample and tissues



# Create overlapping sliding window  of averaged expression (mean CPM) along the scaffold :
## a) vector including scaffolds, genes coordinates and average expression
expr_gr<-GRanges(seqnames = cpm_mica_sum$seqnames_mica,
                 ranges =IRanges(start=cpm_mica_sum$start,end = cpm_mica_sum$end),
                 expr=cpm_mica_sum$mean_cpm)
scaff<-GRanges(seqnames = 'CalNHptg000013l',ranges = IRanges(star=1,end=196682421)) # get length of scaffold from genome index files
## b) Sliding window along the scaffold
win<-unlist(slidingWindows(scaff,width = 5000000,step=2500000))
## c) overlap both
overlaps<-findOverlaps(win,expr_gr)
## d) generate summary statistics along the windows
win_mean<-aggregate(expr ~ queryHits(overlaps), data=as.data.frame(expr_gr[subjectHits(overlaps)]),
                    FUN=mean)
## add the summary statistics to the sliding windows vector
win$mean_expr<-NA
win$mean_expr[win_mean$`queryHits(overlaps)`]<-win_mean$expr
win<-data.frame(win)
win[is.na(win$mean_expr),]$mean_expr<-0


png('MICA_scaff_13lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mica_sum,aes(x=start,y=mean_cpm))+ geom_point() +   
  ylab('averaged CPM')  + xlab('position (Mb)')+
  scale_x_continuous(labels = c(0,50,100,150,200))+
  geom_line(data=win,aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=41509844,xmax=46509844,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()


# M. longicaudus ####
dgList_milo<-dgList[,99:172]
dgList_milo$samples<-droplevels(dgList_milo$samples)
dgList_milo<-calcNormFactors(dgList_milo)
tokeep<-filterByExpr(dgList_milo,)
dgList_milo<-dgList_milo[tokeep,]
dgList_milo<-calcNormFactors(dgList_milo)


cpm_milo<-data.frame(cpm(dgList_milo,normalized.lib.sizes=T))
cpm_milo$gene_id<-rownames(cpm_milo)
cpm_milo_merge<-merge(annotation_milo[c(1:3,10)],cpm_milo,by='gene_id')
cpm_milo_filt<-cpm_milo_merge[cpm_milo_merge$seqnames_milo%in%c('MiloNHptg000006l','MiloNHptg000008l'),]
cpm_milo_filt_inv<-melt(cpm_milo_filt,id=c('seqnames_milo','gene_id','start','end'),measure.vars = colnames(cpm_milo_filt)[5:78])
cpm_milo_sum<-ddply(cpm_milo_filt_inv,.(seqnames_milo,gene_id,start,end),summarize, mean_cpm=mean(value,na.rm=T))


expr_gr<-GRanges(seqnames = cpm_milo_sum$seqnames_milo,
                 ranges =IRanges(start=cpm_milo_sum$start,end = cpm_milo_sum$end),
                 expr=cpm_milo_sum$mean_cpm)

scaff<-GRanges(seqnames = c('MiloNHptg000006l','MiloNHptg000008l'),ranges = IRanges(start=c(1,1),end=c(92764235,94547169))) # get length from fa.fai

win<-unlist(slidingWindows(scaff,width = 5000000,step=2500000))
overlaps<-findOverlaps(win,expr_gr)

win_mean<-aggregate(expr ~ queryHits(overlaps), data=as.data.frame(expr_gr[subjectHits(overlaps)]),
                    FUN=mean)

win$mean_expr<-NA
win$mean_expr[win_mean$`queryHits(overlaps)`]<-win_mean$expr
win<-data.frame(win)

png('MILO_scaff_n06lew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_milo_sum[cpm_milo_sum$seqnames_milo%in%c('MiloNHptg000006l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  coord_cartesian(ylim=c(0,750)) + 
  ylab('averaged CPM')  + xlab('position (Mb)')+
  scale_x_continuous(labels = c(0,25,50,75,100))+
  scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'MiloNHptg000006l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=37142754,xmax=42142754,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()


png('MILO_scaff_08lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_milo_sum[cpm_milo_sum$seqnames_milo%in%c('MiloNHptg000008l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  coord_cartesian(ylim=c(0,800)) + 
  ylab('averaged CPM')  + xlab('position (Mb)')+
  scale_x_continuous(labels = c(0,25,50,75,100))+
  scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'MiloNHptg000008l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=17493816,xmax=22493816,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()


# M. montanus ####
dgList_mimo<-dgList[,173:241]
dgList_mimo$samples<-droplevels(dgList_mimo$samples)
dgList_mimo<-calcNormFactors(dgList_mimo)
tokeep<-filterByExpr(dgList_mimo,)
dgList_mimo<-dgList_mimo[tokeep,]
dgList_mimo<-calcNormFactors(dgList_mimo)


cpm_mimo<-data.frame(cpm(dgList_mimo,normalized.lib.sizes=T))
cpm_mimo$gene_id<-rownames(cpm_mimo)
cpm_mimo_merge<-merge(annotation_mimo[c(1:3,10)],cpm_mimo,by='gene_id')
cpm_mimo_filt<-cpm_mimo_merge[cpm_mimo_merge$seqnames%in%c('MntNHptg000024l','MntNHptg000026l','MntNHptg000027l','MntNHptg000002l','MntNHptg000003l','MntNHptg000001l','MntNHptg000033l','MntNHptg000018l'),]
cpm_mimo_filt_inv<-melt(cpm_mimo_filt,id=c('seqnames_mimo','gene_id','start','end'),measure.vars = colnames(cpm_mimo_filt)[5:73])
cpm_mimo_sum<-ddply(cpm_mimo_filt_inv,.(seqnames_mimo,gene_id,start,end),summarize, mean_cpm=mean(value,na.rm=T))


expr_gr<-GRanges(seqnames = cpm_mimo_sum$seqnames_mimo,
                 ranges =IRanges(start=cpm_mimo_sum$start,end = cpm_mimo_sum$end),
                 expr=cpm_mimo_sum$mean_cpm)

scaff<-GRanges(seqnames = c('MntNHptg000024l','MntNHptg000026l','MntNHptg000027l','MntNHptg000002l','MntNHptg000003l','MntNHptg000001l','MntNHptg000033l','MntNHptg000018l')
               ,ranges = IRanges(start=c(1,1,1,1,1,1,1,1),
                                 
                                 end=c(137302289,187084708,145824575,160828759,130107430,108950467,130406941,96375034))) # get length from fa.fai

win<-unlist(slidingWindows(scaff,width = 5000000,step=2500000))
overlaps<-findOverlaps(win,expr_gr)

win_mean<-aggregate(expr ~ queryHits(overlaps), data=as.data.frame(expr_gr[subjectHits(overlaps)]),
                    FUN=mean)

win$mean_expr<-NA
win$mean_expr[win_mean$`queryHits(overlaps)`]<-win_mean$expr
win<-data.frame(win)
win[is.na(win$mean_expr),]$mean_expr<-0


png('mimo_scaff_01lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mimo_sum[cpm_mimo_sum$seqnames%in%c('MntNHptg000001l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  coord_cartesian(ylim=c(0,750)) + 
  ylab('averaged CPM')  + xlab('position (Mb)')+
  #scale_x_continuous(labels = c(0,25,50,75,100))+
  #scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'MntNHptg000001l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=47342184,xmax=52342184,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()

png('mimo_scaff_02lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mimo_sum[cpm_mimo_sum$seqnames_mimo%in%c('MntNHptg000002l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  coord_cartesian(ylim=c(0,800)) + 
  ylab('averaged CPM')  + xlab('position (Mb)')+
  scale_x_continuous(labels = c(0,50,100,150))+
  scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'MntNHptg000002l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=77797404,xmax=82797404,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()

png('mimo_scaff_03lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mimo_sum[cpm_mimo_sum$seqnames_mimo%in%c('MntNHptg000003l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  #  coord_cartesian(ylim=c(0,800)) + 
  ylab('averaged CPM')  + xlab('position (Mb)')+
  scale_x_continuous(labels = c(0,50,100,150))+
  #scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'MntNHptg000003l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=71797590,xmax=76797590,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()

png('mimo_scaff_18lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mimo_sum[cpm_mimo_sum$seqnames_mimo%in%c('MntNHptg000018l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  coord_cartesian(ylim=c(0,800)) + 
  ylab('averaged CPM')  + xlab('position (Mb)')+
  scale_x_continuous(labels = c(0,25,50,75,100))+
  scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'MntNHptg000018l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=49663084,xmax=54663084,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()


png('mimo_scaff_24lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mimo_sum[cpm_mimo_sum$seqnames_mimo%in%c('MntNHptg000024l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  coord_cartesian(ylim=c(0,800)) + 
  ylab('averaged CPM')  + xlab('position (Mb)')+
  scale_x_continuous(labels = c(0,50,100,150))+
  scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'MntNHptg000024l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=45138978,xmax=50138978,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)+
  geom_rect(aes(xmin=83915890,xmax=88915890,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()

png('mimo_scaff_26lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mimo_sum[cpm_mimo_sum$seqnames_mimo%in%c('MntNHptg000026l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  coord_cartesian(ylim=c(0,800)) + 
  ylab('averaged CPM')  + xlab('position (Mb)')+
  scale_x_continuous(labels = c(0,50,100,150,200))+
  scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'MntNHptg000026l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=68065417,xmax=73065417,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()

png('mimo_scaff_27lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mimo_sum[cpm_mimo_sum$seqnames_mimo%in%c('MntNHptg000027l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  coord_cartesian(ylim=c(0,800)) + 
  ylab('averaged CPM')  + xlab('position (Mb)')+
  scale_x_continuous(labels = c(0,50,100,150))+
  scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'MntNHptg000027l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=69478679,xmax=74478679,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()


png('mimo_scaff_33lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mimo_sum[cpm_mimo_sum$seqnames_mimo%in%c('MntNHptg000033l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  # coord_cartesian(ylim=c(0,800)) + 
  ylab('averaged CPM')  + xlab('position (Mb)')+
  scale_x_continuous(labels = c(0,50,100,150))+
  #scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'MntNHptg000033l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=65025084,xmax=70025084,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()




# M. ochrogaster ####
dgList_mioc<-dgList[,242:312]
dgList_mioc$samples<-droplevels(dgList_mioc$samples)
dgList_mioc<-calcNormFactors(dgList_mioc)
tokeep<-filterByExpr(dgList_mioc,)
dgList_mioc<-dgList_mioc[tokeep,]
dgList_mioc<-calcNormFactors(dgList_mioc)


cpm_mioc<-data.frame(cpm(dgList_mioc,normalized.lib.sizes=T))
cpm_mioc$gene_id<-rownames(cpm_mioc)
cpm_mioc_merge<-merge(annotation_mioc[c(1:3,10)],cpm_mioc,by='gene_id')
cpm_mioc_filt<-cpm_mioc_merge[cpm_mioc_merge$seqnames_mioc%in%c('ptg000012l','ptg000057l'),]
cpm_mioc_filt_inv<-melt(cpm_mioc_filt,id=c('seqnames_mioc','gene_id','start','end'),measure.vars = colnames(cpm_mioc_filt)[5:75])
cpm_mioc_sum<-ddply(cpm_mioc_filt_inv,.(seqnames_mioc,gene_id,start,end),summarize, mean_cpm=mean(value,na.rm=T))

expr_gr<-GRanges(seqnames = cpm_mioc_sum$seqnames_mioc,
                 ranges =IRanges(start=cpm_mioc_sum$start,end = cpm_mioc_sum$end),
                 expr=cpm_mioc_sum$mean_cpm)

scaff<-GRanges(seqnames = c('ptg000012l','ptg000057l')
               ,ranges = IRanges(start=c(1,1),
                                 
                                 end=c(115553147,138432256)))

win<-unlist(slidingWindows(scaff,width = 5000000,step=2500000))
overlaps<-findOverlaps(win,expr_gr)

win_mean<-aggregate(expr ~ queryHits(overlaps), data=as.data.frame(expr_gr[subjectHits(overlaps)]),
                    FUN=mean)

win$mean_expr<-NA
win$mean_expr[win_mean$`queryHits(overlaps)`]<-win_mean$expr
win<-data.frame(win)
win[is.na(win$mean_expr),]$mean_expr<-0


png('mioc_scaff_12lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mioc_sum[cpm_mioc_sum$seqnames_mioc%in%c('ptg000012l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  # coord_cartesian(ylim=c(0,750)) + 
  ylab('averaged CPM')  + xlab('position (Mb)')+
  scale_x_continuous(labels = c(0,30,60,90,120))+
  #scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'ptg000012l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=53269032,xmax=58269032,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()

png('mioc_scaff_57lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mioc_sum[cpm_mioc_sum$seqnames_mioc%in%c('ptg000057l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  coord_cartesian(ylim=c(0,750)) + 
  ylab('averaged CPM')  + xlab('position (Mb)')+
  scale_x_continuous(labels = c(0,50,100,150))+
  scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'ptg000057l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=81460867,xmax=86460867,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()



# M. oregoni #### 

dgList_mior<-dgList[,313:411]
dgList_mior$samples<-droplevels(dgList_mior$samples)
dgList_mior<-calcNormFactors(dgList_mior)
tokeep<-filterByExpr(dgList_mior,)
dgList_mior<-dgList_mior[tokeep,]
dgList_mior<-calcNormFactors(dgList_mior)


cpm_mior<-data.frame(cpm(dgList_mior,normalized.lib.sizes=T))
cpm_mior$gene_id<-rownames(cpm_mior)
cpm_mior_merge<-merge(annotation_mior[c(1:3,10)],cpm_mior,by='gene_id')
cpm_mior_filt<-cpm_mior_merge[cpm_mior_merge$seqnames%in%c('CVNoHapsptg000001l','CVNoHapsptg000002l','CVNoHapsptg000003l','CVNoHapsptg000005l','CVNoHapsptg000006l','CVNoHapsptg000007l','CVNoHapsptg000008l'),]
cpm_mior_filt_inv<-melt(cpm_mior_filt,id=c('seqnames_mior','gene_id','start','end'),measure.vars = colnames(cpm_mior_filt)[5:75])
cpm_mior_sum<-ddply(cpm_mior_filt_inv,.(seqnames_mior,gene_id,start,end),summarize, mean_cpm=mean(value,na.rm=T))

expr_gr<-GRanges(seqnames = cpm_mior_sum$seqnames,
                 ranges =IRanges(start=cpm_mior_sum$start,end = cpm_mior_sum$end),
                 expr=cpm_mior_sum$mean_cpm)

scaff<-GRanges(seqnames =c('CVNoHapsptg000001l','CVNoHapsptg000002l','CVNoHapsptg000003l','CVNoHapsptg000005l','CVNoHapsptg000006l','CVNoHapsptg000007l','CVNoHapsptg000008l'),
               ranges = IRanges(start=c(1,1,1,1,1,1,1),
                                end=c(299899559,205816821,257893233,245928995,516055207,199578843,197481073))
)

win<-unlist(slidingWindows(scaff,width = 5000000,step=2500000))
overlaps<-findOverlaps(win,expr_gr)

win_mean<-aggregate(expr ~ queryHits(overlaps), data=as.data.frame(expr_gr[subjectHits(overlaps)]),
                    FUN=mean)

win$mean_expr<-NA
win$mean_expr[win_mean$`queryHits(overlaps)`]<-win_mean$expr
win<-data.frame(win)
win[is.na(win$mean_expr),]$mean_expr<-0


png('mior_scaff_01lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mior_sum[cpm_mior_sum$seqnames%in%c('CVNoHapsptg000001l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  coord_cartesian(ylim=c(0,800)) + 
  ylab('averaged CPM')  + xlab('position (Mb)') +
  scale_x_continuous(labels = c(0,100,200,300))+
  scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'CVNoHapsptg000001l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=112619886,xmax=117619886,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)+
  geom_rect(aes(xmin=181372626,xmax=186372626,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()

png('mior_scaff_02lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mior_sum[cpm_mior_sum$seqnames%in%c('CVNoHapsptg000002l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  coord_cartesian(ylim=c(0,800)) + 
  ylab('averaged CPM')  + xlab('position (Mb)') +
  scale_x_continuous(labels = c(0,50,100,150,200))+
  scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'CVNoHapsptg000002l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=97431320,xmax=102431320,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()


png('mior_scaff_03lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mior_sum[cpm_mior_sum$seqnames%in%c('CVNoHapsptg000003l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  coord_cartesian(ylim=c(0,800)) + 
  ylab('averaged CPM')  + xlab('position (Mb)') +
  scale_x_continuous(labels = c(0,100,200,300))+
  scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'CVNoHapsptg000003l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=39803849,xmax=44803849,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)+
  geom_rect(aes(xmin=102264433,xmax=107264433,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)+
  geom_rect(aes(xmin=167144061,xmax=172144061,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)+
  geom_rect(aes(xmin=216974613,xmax=221974613,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()

png('mior_scaff_05lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mior_sum[cpm_mior_sum$seqnames%in%c('CVNoHapsptg000005l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  coord_cartesian(ylim=c(0,800)) + 
  ylab('averaged CPM')  + xlab('position (Mb)') +
  scale_x_continuous(labels = c(0,50,100,150,200,250))+
  scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'CVNoHapsptg000005l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=111837795,xmax=116837795,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()

png('mior_scaff_06lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mior_sum[cpm_mior_sum$seqnames%in%c('CVNoHapsptg000006l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  coord_cartesian(ylim=c(0,800)) + 
  ylab('averaged CPM')  + xlab('position (Mb)') +
  scale_x_continuous(labels = c(0,100,200,300,400,500))+
  scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'CVNoHapsptg000006l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=50034807,xmax=55034807,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)+
  geom_rect(aes(xmin=96920220,xmax=101920220,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)+
  geom_rect(aes(xmin=261778588,xmax=266778588,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)+
  geom_rect(aes(xmin=364807741,xmax=369807741,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()


png('mior_scaff_07lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mior_sum[cpm_mior_sum$seqnames%in%c('CVNoHapsptg000007l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  coord_cartesian(ylim=c(0,800)) + 
  ylab('averaged CPM')  + xlab('position (Mb)') +
  scale_x_continuous(labels = c(0,50,100,150,200))+
  scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'CVNoHapsptg000007l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=81730383,xmax=86730383,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()

png('mior_scaff_08lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mior_sum[cpm_mior_sum$seqnames%in%c('CVNoHapsptg000008l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  coord_cartesian(ylim=c(0,800)) + 
  ylab('averaged CPM')  + xlab('position (Mb)') +
  scale_x_continuous(labels = c(0,50,100,150,200))+
  scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'CVNoHapsptg000008l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=38192049,xmax=43192049,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)+
  geom_rect(aes(xmin=115629162,xmax=120629162,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()



# M. pennsylvanicus ####

dgList_mipe<-dgList[,412:487]
dgList_mipe$samples<-droplevels(dgList_mipe$samples)
dgList_mipe<-calcNormFactors(dgList_mipe)
tokeep<-filterByExpr(dgList_mipe,)
dgList_mipe<-dgList_mipe[tokeep,]
dgList_mipe<-calcNormFactors(dgList_mipe)


cpm_mipe<-data.frame(cpm(dgList_mipe,normalized.lib.sizes=T))
cpm_mipe$gene_id<-rownames(cpm_mipe)
cpm_mipe_merge<-merge(annotation_mipe[c(1:3,10)],cpm_mipe,by='gene_id')
cpm_mipe_filt<-cpm_mipe_merge[cpm_mipe_merge$seqnames_mipe%in%c('PennNHptg000002l','PennNHptg000017l','PennNHptg000006l','PennNHptg000021l','PennNHptg000015l','PennNHptg000009l','PennNHptg000013l'),]
cpm_mipe_filt_inv<-melt(cpm_mipe_filt,id=c('seqnames_mipe','gene_id','start','end'),measure.vars = colnames(cpm_mipe_filt)[5:75])
cpm_mipe_sum<-ddply(cpm_mipe_filt_inv,.(seqnames_mipe,gene_id,start,end),summarize, mean_cpm=mean(value,na.rm=T))


expr_gr<-GRanges(seqnames = cpm_mipe_sum$seqnames_mipe,
                 ranges =IRanges(start=cpm_mipe_sum$start,end = cpm_mipe_sum$end),
                 expr=cpm_mipe_sum$mean_cpm)

scaff<-GRanges(seqnames =c('PennNHptg000002l','PennNHptg000006l','PennNHptg000017l','PennNHptg000021l','PennNHptg000015l','PennNHptg000009l','PennNHptg000013l'),
               ranges = IRanges(start=c(1,1,1,1,1,1,1),
                                end=c(139073293,224121178,131977745,146306843,149966445,113150846,125868076)
                                
               ))


win<-unlist(slidingWindows(scaff,width = 5000000,step=2500000))
overlaps<-findOverlaps(win,expr_gr)

win_mean<-aggregate(expr ~ queryHits(overlaps), data=as.data.frame(expr_gr[subjectHits(overlaps)]),
                    FUN=mean)

win$mean_expr<-NA
win$mean_expr[win_mean$`queryHits(overlaps)`]<-win_mean$expr
win<-data.frame(win)
win[is.na(win$mean_expr),]$mean_expr<-0


png('mipe_scaff_02lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mipe_sum[cpm_mipe_sum$seqnames_mipe%in%c('PennNHptg000002l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  coord_cartesian(ylim=c(0,800)) + 
  ylab('averaged CPM')  + xlab('position (Mb)') +
  scale_x_continuous(labels = c(0,50,100,150))+
  scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'PennNHptg000002l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=38458510,xmax=43458510,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()


png('mipe_scaff_06lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mipe_sum[cpm_mipe_sum$seqnames_mipe%in%c('PennNHptg000006l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  coord_cartesian(ylim=c(0,800)) + 
  ylab('averaged CPM')  + xlab('position (Mb)') +
  scale_x_continuous(labels = c(0,50,100,150,200,250))+
  scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'PennNHptg000006l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=126252391,xmax=131252391,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()


png('mipe_scaff_09lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mipe_sum[cpm_mipe_sum$seqnames_mipe%in%c('PennNHptg000009l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  coord_cartesian(ylim=c(0,800)) + 
  ylab('averaged CPM')  + xlab('position (Mb)') +
  scale_x_continuous(labels = c(0,30,60,90,120))+
  scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'PennNHptg000009l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=51029105,xmax=56029105,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()

png('mipe_scaff_13lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mipe_sum[cpm_mipe_sum$seqnames_mipe%in%c('PennNHptg000013l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  coord_cartesian(ylim=c(0,800)) + 
  ylab('averaged CPM')  + xlab('position (Mb)') +
  scale_x_continuous(labels = c(0,40,80,120))+
  scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'PennNHptg000013l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=61062834,xmax=66062834,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()


png('mipe_scaff_15lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mipe_sum[cpm_mipe_sum$seqnames_mipe%in%c('PennNHptg000015l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  coord_cartesian(ylim=c(0,800)) + 
  ylab('averaged CPM')  + xlab('position (Mb)') +
  scale_x_continuous(labels = c(0,50,100,150))+
  scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'PennNHptg000015l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=68676602,xmax=73676602,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()

png('mipe_scaff_17lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mipe_sum[cpm_mipe_sum$seqnames_mipe%in%c('PennNHptg000017l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  coord_cartesian(ylim=c(0,800)) + 
  ylab('averaged CPM')  + xlab('position (Mb)') +
  scale_x_continuous(labels = c(0,50,100,150))+
  scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'PennNHptg000017l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=52724152,xmax=57724152,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()

png('mipe_scaff_21lnew.png',res=300,height = 1500,width = 1500)
ggplot(cpm_mipe_sum[cpm_mipe_sum$seqnames_mipe%in%c('PennNHptg000021l'),],aes(x=start,y=mean_cpm))+ geom_point() +   
  coord_cartesian(ylim=c(0,800)) + 
  ylab('averaged CPM')  + xlab('position (Mb)') +
  scale_x_continuous(labels = c(0,50,100,150))+
  scale_y_continuous(breaks=c(200,400,600,800), labels = c('200','400','600','800+'))+
  geom_line(data=win[win$seqnames%in%'PennNHptg000021l',],aes(y= mean_expr,x=(start+end)/2),color='darkmagenta',size=0.8)+
  geom_rect(aes(xmin=111664964,xmax=116664964,ymin=-Inf,ymax=Inf),fill='#747BCE',alpha=0.01)
dev.off()

#--------------------------------------------------------------------------------------------------------
