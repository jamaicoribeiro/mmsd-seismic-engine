# MMSD v3.2.7 — Estimativa rápida da aceleração do solo (PGA)

**Modelo de Monitorização Sísmica Dinâmica** · Autor: Jamaico Silva Ribeiro
Código: licença MIT · Relatório técnico: CC BY 4.0

🌍 **Experimentar online (sem instalar nada):**
https://mmsd-seismic-engine-nn8t2u9vr4yv8xskidp42h.streamlit.app/

---

## O que é

O MMSD estima a **aceleração de pico do solo (PGA)** num local, para um sismo já ocorrido ou hipotético, a partir de três dados:

- a **magnitude** do sismo (Mw);
- a **distância** ao sismo (hipocentral ou à rutura);
- o tipo de solo do local, através do **VS30** (velocidade das ondas S nos primeiros 30 m).

O cálculo demora menos de um milissegundo.

> ⚠️ **O MMSD não prevê sismos.** Não diz quando nem onde vai acontecer um sismo. Também **não serve para projeto de estruturas** (para isso usa-se o Eurocódigo 8) nem para decisões de proteção civil. É uma ferramenta **experimental e educativa**.

## Como funciona

É um modelo físico simples:

1. **Fonte de Brune** — o espetro do sismo depende do momento sísmico e da queda de tensão (Δσ).
2. **Caminho** — a energia perde-se com a distância (espalhamento geométrico e atenuação Q, κ).
3. **Teoria das Vibrações Aleatórias (RVT)** — passa do espetro para o valor de pico (PGA).
4. **Solo** — amplificação (760 / VS30)^γ, com **γ = 0,43** calibrado pelo autor (forma de Borcherdt, 1994).

A formulação completa está no relatório técnico.

## Validação

Validado com o **ESM strong-motion flatfile 2018** (Engineering Strong Motion Database, INGV). Os sismos foram divididos ao meio: uma metade para calibrar e a outra, nunca vista pelo modelo, para testar.

| Conjunto de teste | σ (ln) |
|---|---|
| Todos os registos | 1,02 |
| Sismos crustais com Mw de tensor momento | **0,92** |
| + distância ≤ 100 km | 0,87 |
| + VS30 medido | 0,85 |

σ é o desvio-padrão dos resíduos ln(observado/simulado). Com σ ≈ 0,92, cerca de 2 em cada 3 registos reais ficam dentro de um fator ~2,5 da estimativa.

**Descoberta principal:** grande parte do erro inicial vinha dos dados de entrada (magnitudes pouco fiáveis e sismos profundos), não do modelo físico. Com magnitudes de tensor momento, a variação entre sismos (τ) desce de 0,85 para 0,4–0,6.

## Domínio de aplicação

- Sismos **crustais** (profundidade ≤ 35 km)
- Magnitude **Mw 4,0 – 6,5**
- Distância **até 100 km**

Fora deste domínio a app mostra avisos. Limitações conhecidas: subestima muito perto da falha (< 10 km) e em sismos profundos; sobrestima ligeiramente em solos muito moles (VS30 < 180 m/s).

## Ficheiros

| Ficheiro | Conteúdo |
|---|---|
| `mmsd_web.py` | App Streamlit (inclui o motor v3.2.7) |
| `requirements.txt` | Dependências da app |
| `mmsd_completo_v327.py` | Motor + script de validação com o flatfile ESM |
| `Relatorio_Tecnico_MMSD_v327.
