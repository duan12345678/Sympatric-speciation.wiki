Welcome to the Sympatric-speciation wiki!
######Genome annotion
#####Repeat sequence
###RepeatMolder
/data/00/software/Repeatmask/RepeatModeler-2.0/BuildDatabase -name Spalax_galili Galili.Chr.v3.fasta
/data/00/software/Repeatmask/RepeatModeler-2.0/RepeatModeler -pa 30 -database Spalax_galili
ln -s RM*/consensi.fa.classified custom.lib
/data/00/software/Repeatmask/RepeatMasker/RepeatMasker -pa 30 -lib ./custom.lib --gff Galili.Chr.v3.fasta
###repeatMolder+LTR
perl ConvertRepeatMasker2gff.pl Galili.Chr.v3.fasta.out Denovo.gff Denovo
perl LTR.InsertTime.pl Galili.Chr.v3.fasta LTRretriever no 30
sh LTRretriever/LTRretriever.retriever.sh
ln -s LTRretriever/03.LTR_retriever/LTRretriever.genome.fna.mod.LTRlib.redundant.fa .
ln -s ../01.repeatmodeler/custom.lib .
cat custom.lib LTRretriever.genome.fna.mod.LTRlib.redundant.fa /data/00/software/Repeatmask/RepeatMasker/Libraries/RepeatMasker.lib > custom.lib.fix.fa
/data/00/software/Repeatmask/RepeatMasker/RepeatMasker -pa 30 -lib ./custom.lib.fix.fa --gff Galili.Chr.v3.fasta
perl ConvertRepeatMasker2gff.pl Galili.Chr.v3.fasta.out Denovo.gff Denovo
###Repeatmask
/data/00/software/Repeatmask/RepeatMasker/RepeatMasker -pa 30 -pa 30 -nolow -norna -no_is -gff -species Mesangiospermae Galili.Chr.v3.fasta
perl /data/01/user192/qijiao/zhushi_0301/utils/ConvertRepeatMasker2gff.pl Galili.Chr.v3.fasta.out TE.gff TE
##Repeatprotinmask
split_fasta.pl Galili.Chr.v3.fasta split_by_scaffold
for i in split_by_scaffold/* ; do echo /data/00/software/Repeatmask/RepeatMasker/RepeatProteinMask -noLowSimple -pvalue 1e-04 $i ; done > 02.split.running.sh
parallel -j 30 < 02.split.running.sh
cat split_by_scaffold/*annot > Galili.Chr.v3.fasta.repeatproteinmasker.annot
rm -r split_by_scaffold
perl ConvertRepeatMasker2gff.pl Galili.Chr.v3.fasta.repeatproteinmasker.annot TP.gff TP
###trf
trf Galili.Chr.v3.fasta 2 7 7 80 10 50 2000 -d -h
perl ConvertTrf2Gff.pl Galili.Chr.v3.fasta.2.7.7.80.10.50.2000.dat Galili.Chr.v3.fasta.trf.gff
###merge
ln -s ../01.repeatmodeler.fix/Denovo.gff ./Denovo.gff
ln -s ../02.repeatmakser/TE.gff ./TE.gff
ln -s ../03.repeatproteinmask/TP.gff ./TP.gff
ln -s ../04.trf/Fmechowii.fasta.trf.gff ./TRF.gff
cat Denovo.gff TE.gff TP.gff TRF.gff | grep -v -P '^#' | cut -f 1,4,5 | sort -k1,1 -k2,2n -k3,3n > All.repeat.bed
bedtools merge -i All.repeat.bed > All.repeat.merge.bed
bedtools maskfasta -fi Galili.Chr.v3.fasta -bed All.repeat.merge.bed -fo Galili.Chr.v3.fasta.mask
bedtools maskfasta -fi Galili.Chr.v3.fasta -bed All.repeat.merge.bed -fo Galili.Chr.v3.fasta.mask_soft -soft
grep -v 'Class=Unknown;' Denovo.gff > Denovo.gff.known
grep -v 'Class=Unknown;' TE.gff > TE.gff.known
grep -v 'Class=Unknown;' TP.gff > TP.gff.known
grep -v 'Class=Unknown;' TRF.gff > TRF.gff.known
perl bed_intersect.pl TRF.gff.known Denovo.gff.known TRF.gff.known.noDenovo
perl bed_intersect.pl TP.gff.known Denovo.gff.known TP.gff.known.noDenovo
perl bed_intersect.pl TE.gff.known Denovo.gff.known TE.gff.known.noDenovo
perl gff_rep_summary.pl final_rep_dir Denovo.gff.known TE.gff.known.noDenovo TRF.gff.known.noDenovo  TP.gff.known.noDenovo
perl lenbed.pl All.repeat.merge.bed > All.repeat.merge.bed.len
cat final_rep_dir/99.SUMMARY2 final_rep_dir/99.SUMMARY3 All.repeat.merge.bed.len > SUMMARY.FINAL.txt
#####RNA seq
/data/00/software/hisat/hisat2-2.1.0/hisat2-build Galili.Chr.v3.fasta Spalax_galili 1> hisat2-index.log 2>&1\n
/data/00/software/hisat/hisat2-2.1.0/hisat2 --new-summary -p2 -x $pre -1 -$fq_1 -2 $fq_2 -S $sam
