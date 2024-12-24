########call_snp
fastp -l 45 -q 20 -i /data/01/SNP/raw_data/$i_1.fq.gz -I /data/01/SNP/raw_data/$i_2.fq.gz -o /data/01/SNP/raw_data/$i_1_out.fq.gz -O /data/01/SNP/raw_data/$i_2_out.fq.gz
samtools faidx /data/01/SNP/genome/Galili.Chr.v3.fasta 
bwa index /data/01/SNP/genome/Galili.Chr.v3.fasta
gatk CreateSequenceDictionary -R Galili.Chr.v3.fasta -O Spala_galili.dict
time bwa mem -t 30 -R '@RG\tID:$i\tPL:illumina\tLB:$i\tSM:$i' Galili.Chr.v3.fasta $i_1_out.fq.gz $i_2_out.fq.gz | samtools view -Sb - > $i.bam
time samtools sort -@ 4 -m 4G -O bam -o $i.sort.bam $i.bam
time gatk MarkDuplicates -I $i.sort.bam  -O $i.sort.markdup.bam -M $i.sort.markdup_metrics.txt
time samtools index $i.sort.markdup.bam
time gatk HaplotypeCaller -R /data/01/SNP/genome/Galili.Chr.v3.fasta --emit-ref-confidence GVCF -I $i.sort.markdup.bam -O $i.g.vcf.gz
time gatk CombineGVCFs -R /data/01/SNP/genome/Galili.Chr.v3.fasta --variant $i.g.vcf.gz --variant $i.g.vcf.gz --variant $i.g.vcf.gz -O hebing.g.vcf.gz
time gatk GenotypeGVCFs -R /data/01/SNP/genome/Galili.Chr.v3.fasta -V hebing.g.vcf.gz  -O  hebing.vcf.gz
time tabix -p vcf hebing.vcf.gz
time gatk SelectVariants -select-type SNP -V hebing.vcf.gz -O ./hebing.snp.vcf.gz
time gatk VariantFiltration -V ./hebing.snp.vcf.gz --filter-expression "QD < 2.0 || MQ < 40.0 || FS > 60.0 || SOR > 3.0 || MQRankSum < -12.5 || ReadPosRankSum < -8.0" --filter-name "Filter" -O ./hebing.snp.filter.vcf.gz
bcftools filter -g 5 -O v hebing.snp.filter.vcf.gz -o hebing.snp.filter_5.vcf.gz
vcftools --gzvcf hebing.snp.filter_5.vcf.gz --max-missing 0.8 --mac 3 --minQ 30 --recode --recode-INFO-all --out final_hebing.snp.filter_5.vcf.gz --min-meanDP 3 --max-meanDP 50


########snp analy
####pca
vcftools --vcf  final_hebing.snp.filter_5.vcf.gz --plink --out final_hebing_spalax_galili
plink --noweb --file final_hebing_spalax_galili --make-bed --out final_hebing_spalax_galili
gcta64 --bfile final_hebing_spalax_galili --make-grm --autosome --out final_hebing_spalax_galili
gcta64 --grm Db --pca 3 --out Db.out
------------R-----------------------------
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
####admixture
plink --noweb --file final_hebing_spalax_galili.plink --geno 0.05 --maf 0.05 --hwe 0.0001 --make-bed --out final_hebing_spalax_galili.plink
for k in 1 2 3 4 5; do admixture --cv final_hebing_spalax_galili.plink.bed $k | tee log${k}.out; done
for k in 1 2 3 4 5;do/data/01/user192/qijiao/genome.Admixture/dist/admixture_linux-1.3.0/admixture --cv final_hebing_spalax_galili.plink.bed $k | tee log${k}.out; done
grep -h CV log*.out
----------------R--------------------------------------------
par(mfrow = c(2,2),mar = c(3,3,2,1))
b <- read.table(file = "final_hebing_spalax_galili.2.Q ",header = F)
barplot(t(as.matrix(b)),col=rainbow(2),xlab="Individual",ylab="Ancestry",main="k=2",border=NA)
c <- read.csv(file = "final_hebing_spalax_galili.3.Q",header = F)
barplot(t(as.matrix(c)),col=rainbow(3),xlab="Individual",ylab="Ancestry",main="k=3",border=NA)
d<-read.table(file ="final_hebing_spalax_galili.4.Q",header = TRUE)
barplot(t(as.matrix(d)),col=rainbow(4),xlab="Individual",ylab="Ancestry",main="k=4",border=NA)
e<-read.table(file = "final_hebing_spalax_galili.5.Q",header= TRUE)
barplot(t(as.matrix(e)),col=rainbow(5),xlab="Individual",ylab="Ancestry",main="k=5",border=N
#####the neighbor-joining (NJ) 
vcftools --gvcf final_hebing.snp.filter_5.vcf.gz --plink --out flt.bi.hwe0001
plink --file flt.bi.hwe0001 --distance-matrix --out flt.bi.hwe0001
perl /data/01/user157/fenshu/njtree/0.mdist2phylip.pl flt.flt.bi.nohowe.mdist flt.flt.bi.nohowe.ped flt.flt.bi.nohowe.vcf.out
#####  The mitochondrial phylogenetic tree
cat *.fasta > all.mo.fasta
mafft all.mo.fasta  > all.mo.aligend.fa
iqtree -s all.mo.aligend.fa
##### fastsimcoal
fsc27 -t model1.tpl -e model1.est -n 100000 -L 50 -c30 -B30 -l10 -M -q
python3 /data/01/slurm.10.buildJob.py -s 9 -i 100.sh
sh fsc-selectbestrun.sh
sh calculateAIC.sh