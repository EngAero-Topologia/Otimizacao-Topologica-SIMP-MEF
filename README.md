# Otimização Topológica de Painéis Estruturais Aeronáuticos

## Sobre o projeto

Este repositório disponibiliza a implementação computacional desenvolvida para o Trabalho de Graduação intitulado "Otimização Topológica de Painéis Estruturais Aeronáuticos Submetidos à Compressão utilizando Métodos Numéricos em 2D".

**Autora:** Raquel de Melo Aleixo Soares  
**Instituição:** Universidade do Vale do Paraíba (UNIVAP)  
**Curso:** Engenharia Aeronáutica e Espaço  
**Ano:** 2026

## Metodologia

O código foi desenvolvido em Python e utiliza o Método dos Elementos Finitos (MEF) associado ao método SIMP para a otimização topológica de um painel estrutural bidimensional submetido à compressão.

A função objetivo consiste na minimização da compliance estrutural, considerando uma restrição volumétrica.

## Bibliotecas necessárias

- NumPy
- SciPy
- Matplotlib

Para instalar as bibliotecas, execute no terminal:

```bash
pip install numpy scipy matplotlib
```

## Instruções de execução

Baixe o arquivo `otimizacao_placa_compressao_esparsa.py` e execute o seguinte comando no terminal, a partir da pasta em que o arquivo foi salvo:

```bash
python otimizacao_placa_compressao_esparsa.py
```

## Parâmetros da simulação

| Parâmetro | Valor |
|---|---|
| Comprimento | 200 mm |
| Altura | 50 mm |
| Espessura | 1 mm |
| Malha | 80 x 20 |
| Número de elementos | 1600 |
| Tipo de elemento | Q4 |
| Módulo de elasticidade | 70 GPa |
| Coeficiente de Poisson | 0,33 |
| Força compressiva | -500 N |
| Fração volumétrica | 70% |
| Fator de penalização | 3 |
| Raio do filtro | 7,5 mm |
| Densidade mínima | 0,001 |
| Tolerância de convergência | 0,01 |
| Número máximo de iterações | 200 |

## Reprodução dos resultados

O código está configurado para reproduzir o caso com fração volumétrica de 70%, apresentado no Trabalho de Graduação.

Resultados esperados:

- Compliance final: 24,7485 N·mm
- Fração volumétrica final: 70%
- Número de iterações: 24

A compliance final é recalculada após a última atualização das densidades relativas, garantindo sua correspondência com a topologia final.

## Arquivos gerados

Após a execução, o programa cria automaticamente a pasta `resultados_compressao_70pct`, contendo:

- `topologia.png`: topologia otimizada.
- `convergencia.png`: gráfico de convergência.
- `historico.csv`: histórico das iterações.
- `densidades_finais.csv`: densidades relativas finais.
- `resumo.txt`: resultados numéricos finais.

## Outras frações volumétricas

Para executar outras configurações, basta alterar o parâmetro `VOLFRAC` no início do código.

Recomenda-se também alterar o nome da pasta de saída (`PASTA_SAIDA`) para evitar a sobrescrita dos resultados anteriores.

## Limitações do modelo

O modelo considera elasticidade linear, estado plano de tensões e carregamento estático.

A análise é restrita à resposta estrutural no plano, não contemplando fenômenos de instabilidade estrutural, como a flambagem.

## Resultados da simulação — Fração volumétrica de 70%

### Topologia otimizada

![Topologia otimizada](resultados_compressao_70pct/topologia.png)

### Histórico de convergência

![Histórico de convergência](resultados_compressao_70pct/convergencia.png)
