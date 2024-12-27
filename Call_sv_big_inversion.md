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
plink --make-bed --geno 0.05 --maf 0.05 --hwe 0.01 --file Sheep_anno --out ./structure/Sheep_anno

####