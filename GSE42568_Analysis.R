# GSE42568: Gene Expression Analysis of Breast Cancer

library(MASS)

# Data import and sample annotation
file <- file.choose()
dat <- read.table(file, header=TRUE, sep="\t", row.names=1,
                  comment.char="!", check.names=FALSE)
stopifnot(identical(dim(dat), c(54675L, 121L)), sum(is.na(dat))==0,
          all(sapply(dat, is.numeric)),
          identical(colnames(dat), paste0("GSM", 1045191:1045311)))
ann <- factor(c(rep("Normal",17),rep("Cancer",104)),
              levels=c("Normal","Cancer"))
ann.dat <- data.frame(Sample=colnames(dat),Class=ann)
print(dim(dat))
print(head(dat[,1:6]))
print(table(ann))
print(range(dat))
cols <- c(Normal="blue",Cancer="red")

# Expression distribution and normalization
# Expression values were previously log2 transformed and GC-RMA normalized.
print(summary(as.numeric(as.matrix(dat))))
sample.mean <- apply(dat,2,mean)
sample.median <- apply(dat,2,median)
sample.sd <- apply(dat,2,sd)
print(summary(sample.mean))
print(summary(sample.median))
print(summary(sample.sd))
par(mfrow=c(1,1),mar=c(5.1,4.1,4.1,2.1),mgp=c(3,1,0))
boxplot(dat,col=cols[as.character(ann)],outline=FALSE,xaxt="n",
        xlab="Samples",ylab="Log2 Expression",
        main="Distribution of Gene Expression Across Samples")
legend("topright",legend=names(cols),fill=cols,cex=.8)
hist(as.numeric(as.matrix(dat)),breaks=50,col="cyan",border="blue",
     main="Distribution of Gene Expression Values",xlab="Log2 Expression")

# Exploratory analysis and sample quality control
dat.pca <- prcomp(t(dat),center=TRUE,scale.=FALSE,rank.=5)
pca.percent <- 100*dat.pca$sdev^2/sum(dat.pca$sdev^2)
print(round(pca.percent[1:5],2))
pca.plot <- function(pca,groups,title,labels=NULL) {
  pct <- 100*pca$sdev^2/sum(pca$sdev^2)
  plot(pca$x[,1],pca$x[,2],pch=21,bg=cols[as.character(groups)],
       xlab=paste0("PC1 (",round(pct[1],2),"%)"),
       ylab=paste0("PC2 (",round(pct[2],2),"%)"),main=title)
  legend("topright",legend=names(cols),pt.bg=cols,pch=21,cex=.8)
  if(length(labels)>0) text(pca$x[labels,1],pca$x[labels,2],
                           labels=rownames(pca$x)[labels],
                           pos=ifelse(rownames(pca$x)[labels]=="GSM1045211",1,3),cex=.6)
}
dat.cor <- cor(dat)
avg.cor <- numeric(ncol(dat))
for(i in 1:ncol(dat)) {
  same.class <- which(ann==ann[i])
  avg.cor[i] <- mean(dat.cor[i, same.class[same.class!=i]])
}
sample.iqr <- apply(dat,2,IQR)
pc.dist <- numeric(ncol(dat))
flag.cor <- flag.iqr <- flag.pc <- rep(FALSE,ncol(dat))

# Screen each class using three median absolute deviations.
for(g in levels(ann)) {
  i <- which(ann==g)
  z <- dat.pca$x[i,1:5]
  pc.dist[i] <- sqrt(rowSums(scale(z, center=TRUE, scale=FALSE)^2))

  if(mad(avg.cor[i])>0) {
    flag.cor[i] <- avg.cor[i] < median(avg.cor[i])-3*mad(avg.cor[i])
  }
  if(mad(sample.iqr[i])>0) {
    flag.iqr[i] <- abs(sample.iqr[i]-median(sample.iqr[i])) > 3*mad(sample.iqr[i])
  }
  if(mad(pc.dist[i])>0) {
    flag.pc[i] <- abs(pc.dist[i]-median(pc.dist[i])) > 3*mad(pc.dist[i])
  }
}
qc <- data.frame(Sample=colnames(dat),Class=ann,Mean=sample.mean,
                 CV=sample.sd/sample.mean,IQR=sample.iqr,AverageCorrelation=avg.cor,
                 PCdistance=pc.dist,FlagCorrelation=flag.cor,FlagIQR=flag.iqr,
                 FlagPCA=flag.pc,FlagCount=flag.cor+flag.iqr+flag.pc)
print(qc[qc$FlagCount>0,])
pca.plot(dat.pca,ann,"Exploratory PCA of GSE42568",
                                       which(qc$FlagCount>0))
cor.heatmap <- function(r, groups, title) {
  hc <- hclust(as.dist(1-r), method="average")
  hm.colors <- colorRampPalette(c("navy", "white", "red"))(100)
  limits <- c(0.4,1)
  old.oma <- par("oma")
  par(oma=c(0,0,2.5,0))
  stats::heatmap(r, Rowv=as.dendrogram(hc), Colv="Rowv", symm=TRUE,
          scale="none", col=hm.colors,
          breaks=seq(limits[1],limits[2],length.out=101),
          RowSideColors=cols[as.character(groups)],
          ColSideColors=cols[as.character(groups)],
          labRow=rep("",nrow(r)), labCol=rep("",ncol(r)),
          margins=c(5,5),
          xlab="Pearson r: navy = 0.40, white = 0.70, red = 1.00",
          ylab="Class strips: blue = normal, red = cancer")
  mtext(title,side=3,outer=TRUE,line=.7,font=2,cex=1.2)
  par(oma=old.oma)
}
cor.heatmap(dat.cor,ann,"Sample Correlation Heatmap")
par(mfrow=c(1,1),mar=c(5.1,4.1,4.1,2.1),mgp=c(3,1,0))
plot(seq_along(ann),avg.cor,pch=21,bg=cols[as.character(ann)],
     xlab="Sample index",ylab="Mean within-class correlation",main="Average Sample Correlation")
text(which(flag.cor),avg.cor[flag.cor],labels=qc$Sample[flag.cor],
     pos=ifelse(qc$Sample[flag.cor]=="GSM1045194",1,3),cex=.65)
legend("bottomright",legend=names(cols),pt.bg=cols,pch=21)
plot(sample.mean,qc$CV,pch=21,bg=cols[as.character(ann)],xlab="Mean log2 expression",
     ylab="CV of log2 expression",main="Sample CV vs Mean")
i <- which(qc$FlagCount>0)
text(sample.mean[i],qc$CV[i],qc$Sample[i],
     pos=ifelse(qc$Sample[i]=="GSM1045194",1,3),cex=.6)
legend("bottomright",legend=names(cols),pt.bg=cols,pch=21)
# Remove statistical outliers flagged by at least two criteria.
candidates <- qc$Sample[qc$FlagCount>=2]
print(qc[qc$FlagCount>=2,])
keep.samples <- !colnames(dat) %in% candidates
dat.clean <- dat[,keep.samples,drop=FALSE]
ann.clean <- droplevels(ann[keep.samples])
print(c(Removed=length(candidates),Retained=ncol(dat.clean)))
print(table(ann.clean))
clean.pca <- prcomp(t(dat.clean),center=TRUE,scale.=FALSE,rank.=5)
print(round(100*clean.pca$sdev[1:5]^2/sum(clean.pca$sdev^2),2))
pca.plot(clean.pca,ann.clean,"Exploratory PCA After Outlier Removal")

# Low-expression filtering
# Retain variable probes with mean expression at least one log2 unit above the observed floor.
mean.cut <- 3.312812
filter.genes <- function(x) {
  m <- apply(x,1,mean)
  s <- apply(x,1,sd)
  m>=mean.cut & s>0
}
gene.mean <- apply(dat.clean,1,mean)
gene.sd <- apply(dat.clean,1,sd)
gene.cv <- gene.sd/gene.mean
keep.genes <- filter.genes(dat.clean)
plot(gene.mean,gene.cv,pch=16,cex=.35,col=ifelse(keep.genes,"gray40","tomato"),
     xlab="Mean log2 expression",ylab="CV of log2 expression",main="Gene Noise Filtering")
abline(v=mean.cut,col="blue",lwd=2,lty=2)
legend("topright",c("Retained","Filtered",paste("Mean cutoff =",mean.cut)),
       col=c("gray40","tomato","blue"),pch=c(16,16,NA),
       lty=c(0,0,2),lwd=c(1,1,2))
dat.filt <- dat.clean[keep.genes,,drop=FALSE]
print(dim(dat.filt))
filtered.pca <- prcomp(t(dat.filt),center=TRUE,scale.=FALSE,rank.=5)
print(round(100*filtered.pca$sdev[1:5]^2/sum(filtered.pca$sdev^2),2))
pca.plot(filtered.pca,ann.clean,"PCA of Filtered Probes Before Selection")

# Normality and variance assessment
set.seed(42568)
probe.check <- sample(rownames(dat.filt),min(200,nrow(dat.filt)))
shapiro.safe <- function(x) if(length(unique(x))<2) NA_real_ else shapiro.test(x)$p.value
assess <- function(x,g) {
  a <- x[g=="Cancer"]
  b <- x[g=="Normal"]
  c(ShapiroCancer=shapiro.safe(a),ShapiroNormal=shapiro.safe(b),
    Ftest=if(var(a)>0 && var(b)>0) var.test(a,b)$p.value else NA_real_)
}
assumptions <- t(apply(dat.filt[probe.check,,drop=FALSE],1,assess,g=ann.clean))
print(colMeans(assumptions<.05,na.rm=TRUE))
par(mfrow=c(2,3),mar=c(3,3,2.5,1),mgp=c(1.8,.6,0))
for(p in probe.check[1:3]) for(g in levels(ann.clean)) {
  z <- as.numeric(unlist(dat.filt[p,ann.clean==g],use.names=FALSE))
  qqnorm(z,main=paste(p,g),cex=.65)
  qqline(z,col="red")
}
par(mfrow=c(1,1),mar=c(5.1,4.1,4.1,2.1),mgp=c(3,1,0))
hist(assumptions[,"Ftest"],breaks=20,col="lightblue",main="F-test p-values (sampled probes)",xlab="p-value")
abline(v=.05,col="red",lwd=2)

# Differential expression and multiple testing correction
# Rank-based testing accommodates nonnormality; F-tests are descriptive.
alpha <- .05
wilcox.two <- function(x,sam) {
  u <- wilcox.test(as.numeric(x[sam]),as.numeric(x[!sam]),
                   alternative="two.sided",exact=FALSE)
  return(u$p.value)
}
differential <- function(x,g) {
  p <- apply(x,1,wilcox.two,sam=g=="Cancer")
  cancer.mean <- apply(x[,g=="Cancer",drop=FALSE],1,mean)
  normal.mean <- apply(x[,g=="Normal",drop=FALSE],1,mean)
  data.frame(Probe=rownames(x),Log2FC=cancer.mean-normal.mean,
             Pvalue=p,FDR=p.adjust(p,method="BH"),row.names=rownames(x))
}
res <- differential(dat.filt,ann.clean)
selected <- !is.na(res$FDR) & res$FDR<alpha
sig <- res[selected,]
sig <- sig[order(sig$FDR),]
print(head(sig,10))
print(nrow(sig))
print(sum(is.na(res$Pvalue)))
if(nrow(sig)<10) stop("Fewer than 10 significant probes; inspect results before proceeding.")
hist(sig$FDR,breaks=seq(0,alpha,length.out=26),col="lightblue",border="blue",
     main="BH-adjusted P-values of Retained Probes",xlab="Adjusted p-value (FDR)")
plot(res$Log2FC,-log10(pmax(res$FDR,.Machine$double.xmin)),pch=16,cex=.45,
     col=ifelse(selected,"red","gray60"),xlab="Log2 fold change (Cancer - Normal)",
     ylab="-log10(BH-adjusted p-value)",main="Differential Expression")
abline(h=-log10(alpha),lty=2)
legend("bottomleft",c("Significant (FDR < 0.05)","Not significant", "FDR = 0.05"),
       col=c("red","gray60","black"),pch=c(16,16,NA),
       lty=c(0,0,2),cex=.8)

# Confirmatory analysis and clustering
# Full-cohort feature selection makes these visualizations descriptive.
dat.sig <- dat.filt[sig$Probe,,drop=FALSE]
sig.pca <- prcomp(t(dat.sig),center=TRUE,scale.=FALSE,rank.=5)
print(round(100*sig.pca$sdev[1:5]^2/sum(sig.pca$sdev^2),2))
pca.plot(sig.pca,ann.clean,"PCA of Significant Probes")
sig.cor <- cor(dat.sig)
cor.heatmap(sig.cor,ann.clean,"Correlation Heatmap of Significant Probes")
hc <- hclust(as.dist(1-sig.cor),method="average")
cl <- cutree(hc,k=2)
print(table(Actual=ann.clean,Cluster=cl))
par(mfrow=c(1,1),mar=c(5.1,4.1,4.1,2.1),mgp=c(3,1,0))
par(mar=c(8,4,4,2))
plot(hc,labels=paste(ann.clean,seq_along(ann.clean),sep="_"),
                            cex=.48,main="Hierarchical Clustering of Samples",xlab="",sub="")
rect.hclust(hc,k=2,border="blue")

# PCA and LDA classification
# Preserve the original stratified split, restricted to retained samples.
# Feature selection and PCA use training data only; cohort-wide QC and
# previous test-set inspection limit this to exploratory internal validation.
set.seed(42568)
normal <- which(ann=="Normal")
cancer <- which(ann=="Cancer")
train.normal <- sample(normal,floor(.7*length(normal)))
train.cancer <- sample(cancer,floor(.7*length(cancer)))
train.original <- sort(c(train.normal,train.cancer))
test.original <- setdiff(seq_along(ann),train.original)
train <- which(colnames(dat.clean) %in% colnames(dat)[train.original])
test <- which(colnames(dat.clean) %in% colnames(dat)[test.original])
stopifnot(length(intersect(train,test))==0,
          length(train)+length(test)==ncol(dat.clean))
print(table(Training=ann.clean[train]))
print(table(Testing=ann.clean[test]))
train.raw <- dat.clean[,train,drop=FALSE]
train.filt <- train.raw[filter.genes(train.raw),,drop=FALSE]
train.res <- differential(train.filt,ann.clean[train])
train.sig <- train.res[!is.na(train.res$FDR)&train.res$FDR<alpha,]
train.sig <- train.sig[order(train.sig$FDR),]
if(nrow(train.sig)<10) stop("Too few training-only significant probes for classification.")
train.x <- t(dat.clean[train.sig$Probe,train,drop=FALSE])
test.x <- t(dat.clean[train.sig$Probe,test,drop=FALSE])
model.pca <- prcomp(train.x,center=TRUE,scale.=FALSE,rank.=5)
k <- 5
stopifnot(ncol(model.pca$x)>=k, sum(model.pca$sdev>1e-8)>=k)
train.pc <- model.pca$x[,1:k,drop=FALSE]
test.pc <- predict(model.pca,newdata=test.x)[,1:k,drop=FALSE]
model <- lda(train.pc,grouping=ann.clean[train],prior=c(.5,.5))
pred <- predict(model,test.pc)
cm <- table(Actual=factor(ann.clean[test],levels=levels(ann.clean)),
            Predicted=factor(pred$class,levels=levels(ann.clean)))
print(cm)
accuracy <- sum(diag(cm))/sum(cm)
sensitivity <- cm["Cancer","Cancer"]/sum(cm["Cancer",])
specificity <- cm["Normal","Normal"]/sum(cm["Normal",])
metrics <- c(Accuracy=accuracy,Sensitivity=sensitivity,Specificity=specificity,
             BalancedAccuracy=(sensitivity+specificity)/2)
print(metrics)
par(mfrow=c(1,1),mar=c(5.1,4.1,4.1,2.1),mgp=c(3,1,0))
plot(test.pc[,1],test.pc[,2],pch=ifelse(ann.clean[test]=="Normal",21,24),
     bg=cols[as.character(pred$class)],cex=1.5,xlab="Training PCA: PC1",ylab="Training PCA: PC2",
     main="LDA Predictions on Held-out Samples")
legend("topright",c("Predicted normal","Predicted cancer","Actual normal","Actual cancer"),
       pch=c(22,22,21,24),pt.bg=c("blue","red","white","white"),cex=.75)

# Discriminant gene ranking
# Back-project LDA coefficients to the original probes and orient toward cancer.
weights <- as.numeric(model.pca$rotation[,1:k,drop=FALSE] %*% model$scaling[,1,drop=FALSE])
train.ld <- predict(model,train.pc)$x[,1]
if(mean(train.ld[ann.clean[train]=="Cancer"])<mean(train.ld[ann.clean[train]=="Normal"])) weights <- -weights
ranked <- data.frame(Probe=rownames(model.pca$rotation),Weight=weights)
ranked <- ranked[order(ranked$Weight,decreasing=TRUE),]
# Exclude ambiguous mappings and select distinct Entrez genes.
db <- hgu133plus2.db::hgu133plus2.db
map.entrez <- function(probes) {
  unname(AnnotationDbi::mapIds(db,keys=probes,column="ENTREZID",
                               keytype="PROBEID",multiVals="asNA"))
}
ranked$EntrezID <- map.entrez(ranked$Probe)
ranked$GeneSymbol <- NA_character_
valid <- !is.na(ranked$EntrezID)
ids <- unique(ranked$EntrezID[valid])
syms <- AnnotationDbi::mapIds(db,keys=ids,column="SYMBOL",keytype="ENTREZID",multiVals="asNA")
ranked$GeneSymbol[valid] <- unname(syms[ranked$EntrezID[valid]])
eligible <- ranked[!is.na(ranked$EntrezID)&!is.na(ranked$GeneSymbol),]
pos <- head(eligible[eligible$Weight>0 & !duplicated(eligible$EntrezID),],5)
neg <- eligible[eligible$Weight<0 & !eligible$EntrezID %in% pos$EntrezID,]
neg <- neg[order(neg$Weight),]
neg <- head(neg[!duplicated(neg$EntrezID),],5)
if(nrow(pos)<5 || nrow(neg)<5) stop("Insufficient distinct positive/negative features: review ranking.")
top <- rbind(pos,neg)
top$Direction <- rep(c("Positive","Negative"),each=5)
print(top)
par(mar=c(4,10,4,2))
barplot(rev(top$Weight),names.arg=rev(ifelse(is.na(top$GeneSymbol),top$Probe,top$GeneSymbol)),
  horiz=TRUE,las=1,col=rev(ifelse(top$Weight>0,"red","blue")),
  main="Top Positive and Negative Discriminant Weights",xlab="Original-feature LDA weight")
abline(v=0)

# Gene IDs for DAVID
# Use mapped tested genes as the enrichment background.
tested.ids <- map.entrez(res$Probe[!is.na(res$Pvalue)])
sig.ids <- map.entrez(sig$Probe)
background <- unique(na.omit(tested.ids))
foreground <- unique(na.omit(sig.ids))
stopifnot(all(foreground %in% background),length(unique(top$EntrezID))==10)
top10.ids <- as.character(top$EntrezID)
print(top10.ids)
print(c(Top10InSignificant=sum(top10.ids %in% foreground)))
print(c(MappedSignificantGenes=length(foreground),MappedBackgroundGenes=length(background)))
# Sensitivity comparison retaining all original samples.
all.filt <- dat[filter.genes(dat),,drop=FALSE]
all.res <- differential(all.filt,ann)
all.sig <- all.res[!is.na(all.res$FDR)&all.res$FDR<alpha,]
common <- intersect(sig$Probe,all.sig$Probe)
comparison <- data.frame(Analysis=c("Primary: outliers removed","Sensitivity: all samples"),
  Normal=c(sum(ann.clean=="Normal"),sum(ann=="Normal")),
  Cancer=c(sum(ann.clean=="Cancer"),sum(ann=="Cancer")),
  FilteredProbes=c(nrow(dat.filt),nrow(all.filt)),
  SignificantProbes=c(nrow(sig),nrow(all.sig)))
print(comparison)
print(c(CommonSignificantProbes=length(common),
  Jaccard=length(common)/length(union(sig$Probe,all.sig$Probe))))

summary.results <- data.frame(Item=c("Original probes","Original samples","Removed samples","Retained samples",
 "Probes after noise filtering","Testable probes","Significant probes (BH FDR < 0.05)","Training samples","Test samples",
 "Training significant probes","PCA components in LDA","Test accuracy","Test sensitivity","Test specificity","Balanced accuracy"),
 Value=c(nrow(dat),ncol(dat),ncol(dat)-ncol(dat.clean),ncol(dat.clean),nrow(dat.filt),sum(!is.na(res$Pvalue)),
 nrow(sig),length(train),length(test),nrow(train.sig),k,metrics))
summary.results <- rbind(summary.results,data.frame(Item=c("Significant positive mean log2FC","Significant negative mean log2FC","Mapped significant genes","Mapped tested background genes"),Value=c(sum(sig$Log2FC>0),sum(sig$Log2FC<0),length(foreground),length(background))))
print(summary.results,row.names=FALSE)
par(mfrow=c(1,1),mar=c(5.1,4.1,4.1,2.1),mgp=c(3,1,0))

# Functional annotation and enrichment are performed separately in DAVID.
# Inputs: top10.ids, foreground, background.
