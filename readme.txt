Shotgun Metagenomic Profiling
=============================

Competences:
+ Read fastq files
+ Quality control
+ Filtering
+ Understanding the data

COMANDOS E CÓDIGOS | ESTUDO PARA METAGENÔMICA
Semana 1 • Aulas 1 a 4 • Amostra SRR6468499

Referência para consulta em Bash no WSL. Os blocos incluem exemplos e etapas
propostas, além dos comandos já usados. Não execute o arquivo inteiro.
Os caminhos abaixo são os do curso no WSL. A pasta no OneDrive guarda este TXT.
A correção por corte da aula 3 pressupõe que as 148 leituras extras estejam
no fim de R1, como confirmado para esta amostra.

==========================================================================
Aula 1 — Ambiente WSL e preparação do projeto
==========================================================================

Etapa A — Verificar o ambiente

uname -a

lsb_release -a

nproc

free -h

df -h


Etapa B — Criar a estrutura do projeto

mkdir -p ~/metagenomics_course/project_01/{data/raw,data/clean,results/fastqc,results/fastp,reports,scripts,logs,metadata}

mkdir -p ~/metagenomics_course/project_02

cd ~/metagenomics_course

tree -L 3


Etapa C — Instalar as primeiras ferramentas

sudo apt update

sudo apt install -y fastqc fastp pipx tree

pipx ensurepath

pipx install multiqc

fastqc --version
fastp --version
multiqc --version


6. Exercícios da primeira aula

fastqc --help
fastp --help
multiqc --help


Sua primeira tarefa

echo "===== SYSTEM ====="
lsb_release -a

echo "===== CPU ====="
nproc

echo "===== MEMORY ====="
free -h

echo "===== DISK ====="
df -h /

echo "===== FASTQC ====="
fastqc --version

echo "===== FASTP ====="
fastp --version

echo "===== MULTIQC ====="
multiqc --version

==========================================================================
Aula 1 — Download da amostra, conversão e controle de qualidade
==========================================================================

3. Instalar o NCBI SRA Toolkit

sudo apt update
sudo apt install -y sra-toolkit

prefetch --version
fasterq-dump --version


4. Baixar nossa primeira amostra

cd ~/metagenomics_course/project_01

mkdir -p data/sra
mkdir -p data/tmp

prefetch SRR6468499 \
  --max-size 5G \
  -O data/sra


5. Converter SRA para FASTQ

fasterq-dump data/sra/SRR6468499 \
  --split-files \
  --threads 8 \
  --outdir data/raw \
  --temp data/tmp

gzip -1 data/raw/*.fastq

ls -lh data/raw/


6. Executar nosso primeiro controle de qualidade

fastqc \
  -t 8 \
  -o results/fastqc \
  data/raw/*.fastq.gz

multiqc results/fastqc \
  -o reports/multiqc_raw

explorer.exe "$(wslpath -w "$PWD/reports/multiqc_raw/multiqc_report.html")"

Verificação adicional do espaço ocupado pelo SRA

du -sh data/sra/

==========================================================================
Aula 2 — Inspeção dos pares e planejamento do trimming
==========================================================================

Etapa A — Inspecionar os identificadores

cd ~/metagenomics_course/project_01

zcat data/raw/SRR6468499_1.fastq.gz | head -n 16

zcat data/raw/SRR6468499_2.fastq.gz | head -n 16


Etapa B — Verificar a integridade dos arquivos

gzip -t data/raw/SRR6468499_1.fastq.gz

gzip -t data/raw/SRR6468499_2.fastq.gz


Etapa C — Verificar a sincronização dos pares

paste \
  <(zcat data/raw/SRR6468499_1.fastq.gz | awk 'NR%4==1 {print $1}') \
  <(zcat data/raw/SRR6468499_2.fastq.gz | awk 'NR%4==1 {print $1}') \
  | awk '$1 != $2 {n++; if(n<=10) print NR,$1,$2} END {print "Total mismatches:",n+0}'


4. Planejamento do trimming com fastp

Exemplo preliminar. Para a execução após sincronizar os pares, veja a aula 3.

fastp \
  -i data/paired/SRR6468499_1.fastq.gz \
  -I data/paired/SRR6468499_2.fastq.gz \
  -o data/clean/SRR6468499_1.clean.fastq.gz \
  -O data/clean/SRR6468499_2.clean.fastq.gz \
  --detect_adapter_for_pe \
  --qualified_quality_phred 20 \
  --unqualified_percent_limit 30 \
  --length_required 50 \
  --n_base_limit 5 \
  --thread 8 \
  --html results/fastp/SRR6468499.html \
  --json results/fastp/SRR6468499.json

==========================================================================
Aula 3 — Sincronização, fastp e controle de qualidade
==========================================================================

Etapa A — Criar os diretórios

cd ~/metagenomics_course/project_01

mkdir -p data/paired data/orphan


Etapa B — Calcular o número de linhas

R2_LINES=$(zcat data/raw/SRR6468499_2.fastq.gz | wc -l)

echo "Total lines: $R2_LINES"
echo "Total reads: $((R2_LINES / 4))"


Etapa C — Gerar o R1 corrigido

zcat data/raw/SRR6468499_1.fastq.gz \
  | head -n "$R2_LINES" \
  | gzip -1 \
  > data/paired/SRR6468499_1.fastq.gz


Etapa D — Preservar os reads órfãos

zcat data/raw/SRR6468499_1.fastq.gz \
  | tail -n "+$((R2_LINES + 1))" \
  | gzip -1 \
  > data/orphan/SRR6468499_1.orphan.fastq.gz


Etapa E — Criar um link simbólico para R2

ln -s ../raw/SRR6468499_2.fastq.gz \
  data/paired/SRR6468499_2.fastq.gz


Etapa F — Validar a correção

for f in data/paired/*.fastq.gz data/orphan/*.fastq.gz
do
    echo "$f"
    zcat "$f" | awk 'END {print "Reads:", NR/4}'
done

paste \
  <(zcat data/paired/SRR6468499_1.fastq.gz | awk 'NR%4==1 {print $1}') \
  <(zcat data/paired/SRR6468499_2.fastq.gz | awk 'NR%4==1 {print $1}') \
  | awk '$1 != $2 {n++} END {print "Total mismatches:",n+0}'


Comando completo

mkdir -p results/fastp data/clean logs

time fastp \
  -i data/paired/SRR6468499_1.fastq.gz \
  -I data/paired/SRR6468499_2.fastq.gz \
  -o data/clean/SRR6468499_1.clean.fastq.gz \
  -O data/clean/SRR6468499_2.clean.fastq.gz \
  --detect_adapter_for_pe \
  --qualified_quality_phred 20 \
  --unqualified_percent_limit 30 \
  --length_required 50 \
  --n_base_limit 5 \
  --thread 8 \
  --html results/fastp/SRR6468499.html \
  --json results/fastp/SRR6468499.json \
  2>&1 | tee logs/SRR6468499_fastp.log


5. Quality control após o trimming

mkdir -p results/fastqc_clean

fastqc \
  -t 8 \
  -o results/fastqc_clean \
  data/clean/*.fastq.gz

multiqc \
  results/fastqc \
  results/fastqc_clean \
  results/fastp \
  -o reports/multiqc_comparison

explorer.exe "$(wslpath -w "$PWD/reports/multiqc_comparison/multiqc_report.html")"

==========================================================================
Aula 4 — Revisão do MultiQC e preparação da referência humana
==========================================================================

3. Um problema encontrado no novo MultiQC

ls -lh results/fastqc_clean/

multiqc \
  results/fastqc \
  results/fastqc_clean \
  results/fastp \
  --fullnames \
  --dirs \
  --force \
  -o reports/multiqc_comparison_v2


Etapa A — Instalação

sudo apt update
sudo apt install -y bowtie2 samtools

bowtie2 --version
samtools --version


Etapa B — Estrutura de diretórios

cd ~/metagenomics_course/project_01

mkdir -p references/human
mkdir -p data/host_depleted
mkdir -p results/host_depletion
mkdir -p logs


Etapa C — Baixar o genoma humano de referência

wget -c \
  https://ftp.ensembl.org/pub/release-113/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz \
  -O references/human/GRCh38.primary.fa.gz

gunzip -k references/human/GRCh38.primary.fa.gz

ls -lh references/human/

==========================================================================
ANEXO | Exemplos, saídas esperadas e código da figura
==========================================================================

[text] 3. Entendendo os arquivos FASTQ
@SRR123456.1 1 length=150
ATGCGTACGTAGCTAGCTAGCTAGCTAGCTAG
+
FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF

[text] Etapa B — Criar a estrutura do projeto
metagenomics_course/
│
├── project_01/
│   ├── data/
│   │   ├── raw/
│   │   └── clean/
│   ├── results/
│   │   ├── fastqc/
│   │   └── fastp/
│   ├── reports/
│   ├── scripts/
│   ├── logs/
│   └── metadata/
│
└── project_02/

[text] 5. Converter SRA para FASTQ
SRR6468499_1.fastq
SRR6468499_2.fastq

[svg] Adaptadores Nextera detectados
<svg viewBox="0 0 340 200" width="100%" xmlns="http://www.w3.org/2000/svg"><text x="170" y="16" font-size="11" fill="currentColor" text-anchor="middle">Fragmento de DNA da biblioteca</text><rect x="20" y="29" width="55" height="24" rx="3" fill="#e07b39" /><rect x="75" y="29" width="190" height="24" fill="#3484c8" /><rect x="265" y="29" width="55" height="24" rx="3" fill="#e07b39" /><text x="47" y="44" font-size="9" fill="#fff" text-anchor="middle">Adapter</text><text x="170" y="44" font-size="10" fill="#fff" text-anchor="middle">DNA insert</text><text x="292" y="44" font-size="9" fill="#fff" text-anchor="middle">Adapter</text><text x="20" y="79" font-size="11" fill="currentColor">Read 1</text><rect x="75" y="66" width="190" height="17" rx="2" fill="#3484c8" /><rect x="265" y="66" width="38" height="17" rx="2" fill="#e07b39" /><path d="M303 64 L316 74.5 L303 85 Z" fill="#e07b39" /><text x="270" y="101" font-size="9" fill="currentColor" text-anchor="middle">Adapter read-through</text><line x1="170" y1="110" x2="170" y2="137" stroke="currentColor" stroke-width="1.5" /><path d="M165 131 L170 139 L175 131" fill="none" stroke="currentColor" stroke-width="1.5" /><text x="180" y="126" font-size="10" fill="currentColor">Trimming</text><rect x="75" y="150" width="190" height="22" rx="3" fill="#3484c8" /><text x="170" y="164" font-size="10" fill="#fff" text-anchor="middle">Clean read</text><rect x="65" y="185" width="10" height="10" fill="#3484c8" /><text x="80" y="194" font-size="10" fill="currentColor">DNA biológico</text><rect x="200" y="185" width="10" height="10" fill="#e07b39" /><text x="215" y="194" font-size="10" fill="currentColor">Adaptador</text></svg>

[text] Etapa B — Calcular o número de linhas
Total lines: 47102472
Total reads: 11775618

[text] Etapa E — Criar um link simbólico para R2
data/
├── raw/
│   ├── SRR6468499_1.fastq.gz
│   └── SRR6468499_2.fastq.gz
├── paired/
│   ├── SRR6468499_1.fastq.gz
│   └── SRR6468499_2.fastq.gz -> ../raw/...
├── orphan/
│   └── SRR6468499_1.orphan.fastq.gz
└── clean/

[text] Etapa F — Validar a correção
Total mismatches: 0

[text] Sequências de adaptadores
R1: CTGTCTCTTATACACATCTCCGAGCCCACGAGAC
R2: CTGTCTCTTATACACATCTGACGCTGCCGACGA

