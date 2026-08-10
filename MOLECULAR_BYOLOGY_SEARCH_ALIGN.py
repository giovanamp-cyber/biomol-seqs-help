###############################################################################
# Código: Programa GenBank + arquivo fasta das sequências + alinhamento
# Programador: Giovana Marrafon
# SCRIPT: 
# 1. encontrar as sequências no GenBank
# 2. eliminar as sequências duplicadas 
# 3. criar arquivo FASTA com as sequências , % GC e NS
# 4. encontrar a região onde as sequências possuem maior similaridade 
# SAÍDA
# Foram encontradas X sequêcias
# arquivo fasta com sequências criado. 
# região de similaridade contendo tamanho do fragmento, % de semelhança, 0 corresponde às bases iguais e 1 às bases que divergem.  
###############################################################################

# instalando o Biopython
# pip install biopython (no terminal)
# instalando o MUSCLE 
# sudo apt-get (ou apenas apt no Cloud Shell) install muscle (no terminal)


###############################################################################
# 1. ENCONTRANDO AS SEQUÊNCIAS NO GENBANK 
###############################################################################

from Bio import Entrez

Entrez.email = str(input("Digite seu email: "))         ##### adicionar email é necessário para entrar no GenBank

# Termo de busca
# Perguntas ao usuário

organismo = input("Qual organismo ou gênero deseja pesquisar? ")

regiao = input("Qual gene ou região deseja pesquisar? ")

tamanho = input("Comprimento máximo da sequência (pb) [1200]: ")

if tamanho == "":
    tamanho = "1200"

termo = f'({organismo}) AND "{regiao}" AND 1:{tamanho}[SLEN]'

print("\nTermo utilizado:")
print(termo)
print()

# Buscar no GenBank
busca = Entrez.esearch(
    db="nucleotide",
    term=termo,
    retmax=100
)

###############################################################################
# 2. Ler o resultado
###############################################################################

ids = Entrez.read(busca)

###############################################################################
# 3. Lista dos IDs encontrados
###############################################################################

lista_ids = ids["IdList"] 

print(f"Foram encontradas {len(ids)} sequências.")

from Bio import SeqIO

from collections import Counter

print("Baixando as sequências...")

handle = Entrez.efetch(
    db="nucleotide",
    id=lista_ids,
    rettype="fasta",
    retmode="text"
)

with open("sequencias.fasta", "w") as arquivo:
    arquivo.write(handle.read())

handle.close()

print("Arquivo sequencias.fasta criado com sucesso!")

arquivo = "sequencias.fasta"


sequencias = list(SeqIO.parse("sequencias.fasta", "fasta"))


print("=" * 60)
print("RELATÓRIO DO FASTA")
print("=" * 60)

print(f"Número de sequências: {len(sequencias)}")

tamanhos = [len(seq.seq) for seq in sequencias]

print(f"Maior sequência : {max(tamanhos)} pb")
print(f"Menor sequência : {min(tamanhos)} pb")
print(f"Tamanho médio   : {sum(tamanhos)/len(tamanhos):.1f} pb")

print()

duplicadas = Counter(str(seq.seq) for seq in sequencias)

n_dup = sum(1 for x in duplicadas.values() if x > 1)

print(f"Sequências duplicadas: {n_dup}")

print()

for registro in sequencias:

    seq = str(registro.seq).upper()

    gc = (seq.count("G") + seq.count("C")) / len(seq) * 100

    n = seq.count("N")

    print(f"{registro.id}")
    print(f" Comprimento : {len(seq)}")
    print(f" GC          : {gc:.2f}%")
    print(f" Ns          : {n}")
    print()

###############################################################################
# 4. ALINHAMENTO MÚLTIPLO COM MUSCLE
###############################################################################

import subprocess
from Bio import AlignIO
from collections import Counter

print("=" * 60)
print("EXECUTANDO O MUSCLE")
print("=" * 60)

subprocess.run(
    [
        "muscle",
        "-align", "sequencias.fasta",
        "-output", "alinhamento.fasta"
    ],
    check=True
)

print("Alinhamento concluído!\n")


###############################################################################
# 5. LENDO O ALINHAMENTO
###############################################################################

alinhamento = AlignIO.read("alinhamento.fasta", "fasta")

print(f"Número de sequências alinhadas : {len(alinhamento)}")
print(f"Comprimento do alinhamento     : {alinhamento.get_alignment_length()} pb")
print()


###############################################################################
# 6. PROCURANDO A MELHOR REGIÃO DE 100 pb
###############################################################################

TAMANHO = 101
MINIMO = 90

melhor_inicio = None
melhor_conservacao = -1

comprimento = alinhamento.get_alignment_length()

for inicio in range(comprimento - TAMANHO + 1):

    conservadas = 0

    for pos in range(inicio, inicio + TAMANHO):

        coluna = alinhamento[:, pos]

        bases = [b for b in coluna if b != "-"]

        if len(bases) == 0:
            continue

        mais_comum = Counter(bases).most_common(1)[0][1]

        if mais_comum == len(bases):
            conservadas += 1

    if conservadas > melhor_conservacao:
        melhor_conservacao = conservadas
        melhor_inicio = inicio


###############################################################################
# 7. MONTANDO A SEQUÊNCIA CONSENSO
###############################################################################

consenso = ""
divergencias = ""

for pos in range(melhor_inicio, melhor_inicio + TAMANHO):

    coluna = alinhamento[:, pos]

    bases = [b for b in coluna if b != "-"]

    if len(bases) == 0:
        consenso += "-"
        divergencias += "1"
        continue

    base, frequencia = Counter(bases).most_common(1)[0]

    consenso += base

    if frequencia == len(bases):
        divergencias += "0"
    else:
        divergencias += "1"


###############

IUPAC = {
    frozenset({"A"}): "A",
    frozenset({"C"}): "C",
    frozenset({"G"}): "G",
    frozenset({"T"}): "T",

    frozenset({"A","G"}): "R",
    frozenset({"C","T"}): "Y",
    frozenset({"G","C"}): "S",
    frozenset({"A","T"}): "W",
    frozenset({"G","T"}): "K",
    frozenset({"A","C"}): "M",

    frozenset({"C","G","T"}): "B",
    frozenset({"A","G","T"}): "D",
    frozenset({"A","C","T"}): "H",
    frozenset({"A","C","G"}): "V",

    frozenset({"A","C","G","T"}): "N"
}


FREQUENCIA_MINIMA = 0.20

###############################################################################
# 7. MONTANDO O CONSENSO COM IUPAC
###############################################################################

consenso = ""

for pos in range(melhor_inicio, melhor_inicio + TAMANHO):

    coluna = alinhamento[:, pos]

    # remove gaps
    bases = [b for b in coluna if b != "-"]

    if len(bases) == 0:
        consenso += "-"
        continue

    # Conta cada base
    contagem = Counter(bases)

    total = len(bases)

    # Se todas são iguais, imprime diretamente
    if len(contagem) == 1:
        consenso += next(iter(contagem))
        continue

    # Caso contrário, aplica a frequência mínima
    bases_iupac = []

    for base, freq in contagem.items():

        if freq / total >= FREQUENCIA_MINIMA:
            bases_iupac.append(base)

    codigo = IUPAC.get(frozenset(bases_iupac), "N")

    consenso += codigo

###############


###############################################################################
# 8. RESULTADO
###############################################################################

print("=" * 60)
print("MELHOR REGIÃO CONSERVADA")
print("=" * 60)

print(f"Início : {melhor_inicio+1}")
print(f"Fim    : {melhor_inicio+TAMANHO}")
print(f"Conservação : {melhor_conservacao}/100")
print()

print(consenso)

