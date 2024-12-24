####FST DXY PI Tajima'D
pixy --stats pi fst dxy --bypass_invariant_check 'yes' --vcf ./ref.galili.chr.sort.vcf.gz --populations Basalt_Chalk.pop --window_size 1000 --n_cores 10 --output_prefix Basalt_Chalk_1K
vcftools --vcf ./ref.galili.chr.sort.vcf.gz --keep Basalt.txt --recode --recode-INFO-all --out Basalt.genome
vcftools --vcf  ./ref.galili.chr.sort.vcf.gz --keep Chalk.txt --recode --recode-INFO-all --out Chalk.genome
vcftools --vcf ./Basalt.genome.sort.vcf.gz --TajimaD 1000 --out Basalt.D
vcftools --vcf ./Chalk.genome.sort.vcf.gz --TajimaD 1000 --out Chalk.D
###Rembonbination rate
java -jar beagle.r1399.jar gt=ref.galili.chr.sort.vcf.gz out=ref.galili.chr.sort.phase
perl  01.split_vcf.pl Dbuzattii.gz.vcf.gz
Perl 02.fastEPRR.pl
sh 02.fastEPRR.pl.step1.sh.sh sh 02.fastEPRR.pl.step2.sh.sh sh 02.fastEPRR.pl.step3.sh.sh
cat chrscaffold*|awk '{a+=$3}END{print a/NR}'
#####Combian
/data/01/user164/software/bedGraphToBigWig    1SNP.Fst  Chr.length   out.bw
/data/01/user164/software/bigWigAverageOverBed  out.bw  重组率.bed   out.txt

------------------------R-----------------------------
library("qqman")
fst<-read.csv("FST.csv",header=TRUE)
fstsubset<-fst[complete.cases(fst),]
SNP<-c(1:(nrow(fstsubset)))
mydf<-data.frame(SNP,fstsubset)
color_set<-c("#8DA0CB","#E78AC3","#A6D854","#FFD92F","#E5C494","#66C2A5","#FC8D62")
manhattan(mydf,chr="Chr",bp="Position",p="fd",snp="SNP",cex=0.6,cex.axis=0.9,ylim=c(0,1),col=color_set,logp=FALSE)