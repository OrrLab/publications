all: hg38_avsnp150.txt hg_38_ensGene.txt hg38_ensGeneMrna.fa

hg38_avsnp150.txt:
	annotate_variation.pl -downdb -build hg38 -webfrom annovar avsnp150 ./
hg_38_ensGene.txt hg38_ensGeneMrna.fa:
	annotate_variation.pl -downdb -build hg38 -webfrom annovar ensGene ./
