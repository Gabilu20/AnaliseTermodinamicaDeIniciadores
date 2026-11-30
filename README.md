# Análise de Alinhamentos e Termodinâmica

Código em R desenvolvido para o meu TCC, com análise de alinhamento de
iniciadores e da termodinâmica entre plataformas.

## Conteúdo

- `AnaliseAlinhamentoeTermodinamica.R`: script principal da análise.
- `sessionInfo.txt`: versões do R e dos pacotes usadas na análise.

## Requisitos

- R versão 4.6.1
- Pacotes do CRAN: tidyverse, gridExtra, patchwork, rentrez, writexl
- Pacotes do Bioconductor: Biostrings, pwalign

## Instalação dos pacotes

```r
install.packages(c("tidyverse", "gridExtra", "patchwork",
                   "rentrez", "writexl", "BiocManager"))

BiocManager::install(c("Biostrings", "pwalign"))
```

## Como executar

1. Abra o script no R ou RStudio.
2. Instale os pacotes acima.
3. Ajuste o caminho dos arquivos de entrada, se necessário.
4. Execute o script.

Observação: o pacote `rentrez` acessa o NCBI pela internet, então é
necessária conexão ativa para executar essa parte.

## Autor

Gabrieli Lucy dos S. L. Portella, Universidade Católica Dom Bosco.

## Como citar

Se usar este código, cite o DOI do Zenodo.

## Licença

MIT
