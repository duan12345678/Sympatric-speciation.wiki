#####Small Structual
####Delly
delly call -g Galili.Chr.v3.fasta -o $i.bcf.gz /data/sv/delly/02.bidui/$i.sort.bam
ls |grep ".bcf.gz.csi"|sed "s/.csi//g"|tr "\n" " " > 02.delly_hebing.sh ####delly merge -o all.sites.bcf $name1.bcf $name2.bcf $name3.bcf ...
delly call -g $reference -v all.sites.bcf -o $name1.geno.bcf $name1.bam
for file in *geno.bcf; do bcftools view $file -O v > $file.vcf; done
for file in *geno.bcf.vcf;  do python3 fillter.py $file; done
####lumpy
smoove call --outdir results-smoove/ --name $sample --fasta $reference -p 1 --genotype $name1.bam
smoove merge --name merged -fasta Galili.Chr.v3.fasta ./results-smoove/*.genotyped.vcf.gz
smoove genotype -d -x -p 1 --name $name1-joint --outdir results-genotyped/ --fasta $reference --vcf merged.sites.vcf.gz $name1.bam
####Manta
/data/01/software/manta-1.6.0.centos6_x86_64/bin/configManta.py --bam name1.bam --referenceFasta Galili.Chr.v3.fasta --runDir $file
python /data/01/sv/manta/$file/runWorkflow.py"
mv /data/01/sv/manta/$file/results/variants/diploidSV.filter.vcf /data/01/sv/manta/$file/results/variants/$file.filter.vcf
####svimmer
for i in *.vcf;do bgzip $i;done
for i in *.vcf.gz;do tabix -p vcf $i;done
svimmer --threads 10 all.vcf.list LG01 LG02 LG03 LG04 ......> input.vcf
graphtyper genotype_sv reference.fasta input.vcf.gz --sams=bam.list --region=LG01:start-end
awk '{print $1, 1, $2}' cishu.LG.fasta.fai > chrpos.bed
gatk MergeVcfs -I concat-a.vcf -I concat-b.vcf -O combine_gatk.vcf
bcftools view --include "SVMODEL='AGGREGATED'" -Oz -o get_agg.vcf.gz combine_gatk.vcf
vcftools --vcf get_agg.vcf --max-missing 0.95 --recode --recode-INFO-all --out vcftools-filliter
python3 04.getlength.py python3 kzr.filter.lengtn.py python3 05.single.sample.py

####vcf
vcftools --vcf test.vcf --weir-fst-pop 1_population.txt --weir-fst-pop 2_population.txt  --out p_1_2—single
cat 0.05Fst.txt | awk '{print $1,$2}'| awk '{print $1,$2-2000,$2+2000}' | tr " " "\t" > 0.05fst.bed
bedtools intersect -wo -F 0.1 -a 0.05fst.bed -b Galili.Chr.v3.fasta.genome.gff | awk -F "\t"  '{print $4"\t"$7"\t"$8"\t"$10"\t"$12}' | sort -u  > 0.05.top.gene

####fenbu
bedtools getfasta -fi Texel.fna -bed DEL.bed > DEL.fastq
####repeat elements for different SV types
singularity exec -B /data -B /home /data/00/software/singularity/TETools RepeatMasker -pa 5 -species human -nolow -no_is -norna -q -dir ./DEL_repeatmasker_repeat DEL.fastq 1>reptmasker.log.o.txt 2>reptmasker.log.e.txt
#### annotation sv
perl -alne 'if ($F[2] eq "gene") {$F[8] =~ /ID=(.*?);/; $name = $1; $start = $F[4] - 1; $end = $start + 20001; print "$F[0]\t$start\t$end\t$name";}' Galili.Chr.v3.fasta.genome.gff | sort -k1,1 -k2,2n -k3,3n | bgzip -c > Galili.genes.downstream.bed.gz
vcfanno_linux64 config.toml ../Galili.filter.vcf > Galili_anno.vcf
####FST
vcftools --vcf ../gene_anno/Galili_anno.vcf --weir-fst-pop Basalt_Chalk --weir-fst-pop high_Tibetan --out Basalt_Chalk
####PCA
vcftools --vcf ../gene_anno/Galili_anno.vcf –plink --out galili_anno
plink –file galili_anno --pca
####admixture
plink --make-bed --geno 0.05 --maf 0.05 --hwe 0.01 --file Galili_anno --out ./structure/Galili_anno
for k in 1 2 3 4 5;do admixture --cv Galili_anno.bed $k| tee log${k}.out;done
awk 'BEGIN{FS=" ";OFS=","}{print $1,$2,$3,$4,$5}' Galili_anno.2.Q > Galili_anno.2.Q.csv
cat Galili_anno.2.Q.csv| sort -t ","  -k 1n -k 2n -k 3n -k 4n > Galili_anno.2.Q.sorted.csv


-------------------------R-----------------------------
###fenbu
##library(tidyverse)
len <- read.table("galili.svlen.txt",header = FALSE)

#len %>% filter(V1=="DEL") %>% group_by(V2) %>% summarise(count=n()) -> DEL
# len %>% filter(V1=="INS") %>% group_by(V2) %>% summarise(count=n()) -> INS
# len %>% filter(V1=="BND") %>% group_by(V2) %>% summarise(count=n()) -> BND
# len %>% filter(V1=="INV") %>% group_by(V2) %>% summarise(count=n()) -> INV
# len %>% filter(V1=="DUP") %>% group_by(V2) %>% summarise(count=n()) -> DUP

ggplot(len,aes(x=V2,fill=V1)) + geom_density(alpha=.3) +
  scale_x_log10() +
  scale_y_continuous(expand = c(0,0),limits=c(0,4)) +
  labs(x = "Variant Length (bp)",fill="SV Type")

####pca
pca <- read.table("D:/fenshu/sv_erdai/2020_2015/plink.eigenvec", header=T)
eigenval <-  read.table("D:/fenshu/sv_erdai/2020_2015/plink.eigenval", header=T)

pca <- pca[,-1] #删除eigenvec文件中的一列，因为其第一列和第二列都是一样的(个体名)

names(pca)[1] <- "ind" #把第一列改名为ind
names(pca)[2:ncol(pca)] <- paste0("PC", 1:(ncol(pca)-1)) #把其余pc值列改名为 pc1……

spp <- rep(NA, length(pca$ind)) #spp此处可以名字可以随意取，最后是要在图中体现，见结果图
spp[grep("Basalt", pca$ind)] <- "B" #将个体名中含有AS的归到AS群体
spp[grep("Chalk", pca$ind)] <- "C" #将个体名中含有ES的归到ES群体
///spp[grep("PunPund", pca$ind)] <- "pundamilia" 这里则是将个体名即第1列(ind列)中含PunPund的归到pundamilia这个群体(物种)，果蝇只有AS和ES两个群体
pca <- as.tibble(data.frame(pca, spp))

a <- ggplot(eigenval, aes(PC, eigenval)) + geom_bar(stat = "identity")
a + ylab("Percentage variance explained") + theme_light()
#上面2行代码是将各个pc值的权重画个图  （the percentage of variance each principal component explains） 如下图
# calculate the cumulative sum of the percentage variance explained
cumsum(eigenval$eigenval)

b<-ggplot(pca, aes(PC1, PC2, col = spp, shape = spp)) + geom_point(size = 3)
b <- b + scale_colour_manual(values = c("red", "blue")) #此处可以设置颜色
b <- b + coord_equal() + theme_light() 
b + xlab(paste0("PC1 (", signif(eigenval$eigenval[1], 3), "%)")) + ylab(paste0("PC2 (", signif(eigenval$eigenval[2], 3), "%)"))

####frequence
/data/01/user192/qijiao/nanospalax/00.data/23.erdaisv/ruanjian_hebing/fenxing/03.anno/00.SvFreq-plot.R
 sv filter based on frequence
freq <- read.table("D:/fenshu/sv_erdai/2020_2015/seq_fre",header = TRUE)

freq[freq=="0/0"] = as.numeric(0)
freq[freq=="1/0"] = as.numeric(1)
freq[freq=="0/1"] = as.numeric(1)
freq[freq=="1/1"] = as.numeric(2)
freq[freq=="./."] = NA

Basalt <- freq %>% select(contains(c("SBN","Basalt"))) 
Basalt <- as.data.frame(lapply(Basalt, as.numeric)) #dataframe?е??ַ???ת????????
Chalk <- freq %>% select(contains(c("SCN","Chalk"))) #"STH"
Chalk <- as.data.frame(lapply(Chalk, as.numeric)) 

# subset(freq,TibetanF >= 0.7 & LowsheepF <= 0.3,select = c(CHROM,POS,TibetanF,LowsheepF))
# prop.table(table(Tibetan$PT35)) #table();   prop.table(table(x)):????Ƶ?? 

# calculate the frequence
g <- function(x){
  out <- c()
  for(i in 1:nrow(x)){
    f = prop.table(table(t(x[i,])))
    tem = f[names(f) == "2"]
    if(length(tem) != 0){
      out <- c(out,tem)
    }else{
      out <- c(out,0)
    }
  }
  return(out)
}

Basaltfreq_2 <- g(Basalt)
Basaltfreq_2 <- as.data.frame(Basaltfreq_2)
Chalkfreq_2 <- g(Chalk)
Chalkfreq_2 <- as.data.frame(Chalkfreq_2)

FreqFilterOut <- cbind(freq,Basaltfreq_2,Chalkfreq_2 )
result1 <- subset(FreqFilterOut,Basaltfreq_2 >= 0.3 & Chalkfreq_2 <= 0.7,select = c(CHR,start,type,Basaltfreq_2,Chalkfreq_2,Gene))
result2 <- subset(FreqFilterOut,Basaltfreq_2 <= 0.7 & Chalkfreq_2 >= 0.3,select = c(CHR,start,type,Basaltfreq_2,Chalkfreq_2,Gene))
result <- rbind(result1,result2)
write.table(result,file = "D:/fenshu/sv_erdai/2020_2015/SvFilter2Freq_abs0.7",quote = FALSE,sep = "\t",row.names = FALSE)
write.table(FreqFilterOut,file = "SvFilter2FreqAll.txt",quote = FALSE,sep = "\t",row.names = FALSE)




#######localpca
for i in `cat list`;do echo "bcftools view ./RefGalili.SNP.bcf.vcf.gz --regions $i -o ./galili_vcf/$i.vcf.gz -Oz" >> split_ctg.sh;Done
for i in `cat list`;do echo " bcftools view ./galili_vcf/$i.vcf.gz -O b -o ./galili_bcf/$i.bcf.gz" >> vcf_bcf.sh;done
for i in {1..26};do chr=./Chr${i}.bcf.gz;echo $chr;bcftools index $chr;done
for i in `cat list`;do Rscript localpca.R $i;done
---------------------------------------R--------------------------------------
library(vegan)
setwd("D:/fenshu/sv_erdai/2020_2015/ctg_localpca")
x_all <- readRDS("ptg$il.all.rds")
x_all <- data.frame(x_all)
x_all$index <- rownames(x_all)
## 字符串数字转数字 【修改x轴坐标】
x_all$index <- gsub('["]',"",x_all$index)
x_all$index <- as.numeric(x_all$index)

x_all$index <- x_all$index / 10
pdf(file=MDS_1D_win1e5_ptg$il.pdf")
plot(x_all$index,x_all$X1,xlab = "ptg000014l (Mb)",ylab="MDS1", main="MDS_1D_ptg$il")
dev.off()
----------------------------------R-------------------------------------------------
#####heterozygosity
python3 pca_heterozygosity.py
----------------------------------R-------------------------------------
#####heterozygosity
library("ggplot2")
install.packages("factoextra")
library(factoextra)
library(tidyverse)
m <- read.table("overall_PC1_score_Chr6_a_l_l.csv",header=T,sep=",")
x <- data.frame(m$pc1_score)
fviz_nbclust(x, kmeans, method='silhouette')
km <- kmeans(x,centers = 3)
m$hetID <- km$cluster
m$hetID <- factor(m$hetID,levels=c(1,2,3))
ggplot(m,aes(x=hetID,y=percent_het,fill=hetID)) + geom_boxplot()+theme_bw() +
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank())
##pca
pca = prcomp(m[2:3])
pca.res = pca[["x"]] %>%
  as.data.frame()
pca.res = cbind(pca.res, m[,11])
colnames(pca.res)[3] = 'group'
pca.var = pca$sdev^2 %>%
  as.data.frame()
pca.var$var = round(pca.var$. / sum(pca.var) * 100, 2) # 计算各主成分所占百分比
pca.var$pc = colnames(pca.res)[1:(ncol(pca.res)-1)]
ggplot(m,aes(pc1_score,pc2_score,color=hetID,pch=hetID))+
  geom_point(alpha=0.8,size=4)+
  theme_bw() +
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank())+
  labs(x = paste('PC1(', pca.var$var[1],'%)', sep = ''),
       y = paste('PC2(', pca.var$var[2],'%)', sep = '')) 
##LD
library(ggplot2)
library(reshape2)
library(viridis)
library(ggpubr)
data <- read.table("D:\\fenshu\\localpca\\1119\\LD\\Chr6\\Chr6_all.ld.txt",header = T )
data1 <- read.table("D:\\fenshu\\localpca\\1119\\LD\\Chr6\\Chr6_9.ld.txt",header = T )  
par(mfrow = c(1,2),mar = c(3,3,2,1))

p1 <- ggplot(data, aes(x = win1/1000000, y = win2/1000000,fill = mean_r2 )) +
  scale_fill_gradient(low = "#fffacc", high = "#243B55", na.value = "#fffacc")+
  geom_tile() +
  theme_minimal()+
  geom_hline(yintercept=108.3)+
  geom_hline(yintercept=122.6)
p2 <- ggplot(data1, aes(x = win2/1000000, y = win1/1000000,fill = mean_r2 )) +
  scale_fill_gradient(low = "#e8eced", high = "#363741", na.value = "#e8eced")+
  geom_tile() +
  theme_minimal()+geom_vline(xintercept=108.3)+
  geom_vline(xintercept=122.6)
ggarrange(p1,p2, labels = c("A", "B"), ncol = 2, nrow = 2)
"#004e92" "#3a6073""
##Recombination
ggplot(m,aes(x=Group,y=recombination,fill=Group)) + geom_boxplot()+theme_bw() +
  stat_compare_means(comparisons = list(c("Inv", "Other")), label = "p.format") 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank())
##Fst
setwd("D:\\fenshu\\localpca\\1119\\Fst")
dt <-read.table("Chr6_10k_fst.txt",header = T)
ggplot(dt,aes(x=dt[,4]/1e6,y=dt[,6]))+
  geom_smooth(aes(y = dt[,6]),method="loess",span = 0.05,color="blue")+
  theme_bw() +
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank())
--------------------------------------------R------------------------------------------
####inversion influence gene
bedtools intersect -a inversion.bed -b gene_name.bed -wo -f 1 |cut -f 8 > inversion_genename.list