STAR index buidling followed this tutorial
https://sydney-informatics-hub.github.io/training-RNAseq/02-BuildAGenomeIndex/index.html

https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/GRCh38.p14.genome.fa.gz
wget ftp://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v29.annotation.gtf.gz

mkdir genome
cd genome

module load star
# set the runThreadN to be one less than your NCPU request!
# STAR --runThreadN 1 --runMode genomeGenerate --genomeDir $GENOMEDIR/STAR --genomeFastaFiles $GENOMEDIR/GRCh38.primary_assembly.genome.chr19.fa --sjdbGTFfile $GENOMEDIR/gencode.v29.primary_assembly.annotation.chr19.gtf



