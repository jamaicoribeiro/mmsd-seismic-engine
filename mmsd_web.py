"""
MMSD v3.2.7 — App Streamlit
Autor: Jamaico Silva Ribeiro | Licença: MIT

Estimativa rápida da aceleração de pico do solo (PGA) pelo modelo de Brune + RVT,
com amplificação de solo (760/VS30)^0.43. Ferramenta experimental e educativa.
Não prevê sismos. Validada com o ESM flatfile 2018 (ver relatório técnico).
"""

import math

import numpy as np
import pandas as pd
import streamlit as st


def _trapezio(y, x):
    """Integração trapezoidal (funciona em qualquer versão do NumPy)."""
    return float(np.sum((y[1:] + y[:-1]) * np.diff(x)) / 2.0)


class MMSDEngine:
    version = "3.2.7"

    def __init__(self, dsigma_pa=17.0e6, gamma=0.43, q0=180.0, eta=0.45,
                 kappa0=0.035, rho=2700.0, vs=3500.0, rad=0.55,
                 vs30_ref=760.0, nao_linear=True):
        self.dsigma_pa = dsigma_pa   # queda de tensão (Pa) - calibrada com sismos crustais do ESM 2018 (Mw de tensor momento)
        self.gamma = gamma           # expoente de amplificação de solo
        self.q0 = q0                 # Q(f) = q0 * f**eta
        self.eta = eta
        self.kappa0 = kappa0         # kappa de alta frequência (s)
        self.rho = rho               # densidade da crosta (kg/m3)
        self.vs = vs                 # velocidade S da crosta (m/s)
        self.rad = rad               # padrão de radiação médio
        self.vs30_ref = vs30_ref     # rocha de referência (m/s)
        self.nao_linear = nao_linear
        self.freqs = np.logspace(np.log10(0.05), np.log10(50.0), 600)

    # ------------------------------------------------------------------
    def fator_solo(self, vs30, pga_rocha_g=0.0):
        """Devolve (fator_final, fator_linear).
        Não-linearidade: só para VS30 < 360 m/s e PGA em rocha > 0.10 g.
        É contínua (vale 1 no limiar) e nunca deixa o fator abaixo de 1."""
        if vs30 <= 0:
            raise ValueError("VS30 deve ser superior a zero.")
        linear = (self.vs30_ref / vs30) ** self.gamma
        if self.nao_linear and pga_rocha_g > 0.10 and vs30 < 360.0:
            reducao = 1.0 - 0.25 * (pga_rocha_g - 0.10) * ((360.0 - vs30) / 360.0)
            return max(1.0, linear * reducao), linear
        return linear, linear

    # ------------------------------------------------------------------
    def pga_rocha(self, mw, r_hipocentral_km, dsigma_pa=None):
        """PGA em rocha de referência (VS30 = 760 m/s), em cm/s², e detalhes."""
        if r_hipocentral_km <= 0:
            raise ValueError("A distância hipocentral deve ser superior a zero.")
        if not 2.0 <= mw <= 8.5:
            raise ValueError("Mw fora do intervalo suportado (2.0 a 8.5).")
        dsigma = self.dsigma_pa if dsigma_pa is None else dsigma_pa
        f = self.freqs

        m0 = 10.0 ** (1.5 * mw + 9.1)                      # N.m (Hanks & Kanamori)
        h_km = 10.0 ** (-0.405 + 0.235 * mw)               # Yenier & Atkinson 2015
        r_km = math.sqrt(r_hipocentral_km ** 2 + h_km ** 2)
        r_m = r_km * 1000.0
        fc = 0.4906 * self.vs * (dsigma / m0) ** (1.0 / 3.0)   # Brune, SI

        c = (self.rad * 2.0 / math.sqrt(2.0)) / (4.0 * math.pi * self.rho * self.vs ** 3)
        fonte = m0 / (1.0 + (f / fc) ** 2)
        q_f = self.q0 * f ** self.eta
        aten = np.exp(-math.pi * f * r_m / (q_f * self.vs)) * np.exp(-math.pi * self.kappa0 * f)
        a_f = (2.0 * math.pi * f) ** 2 * c * fonte / r_m * aten   # m/s

        m0_esp = 2.0 * _trapezio(a_f ** 2, f)
        m2_esp = 2.0 * _trapezio((2.0 * math.pi * f) ** 2 * a_f ** 2, f)
        dur = 1.0 / fc + 0.05 * r_km

        a_rms = math.sqrt(m0_esp / dur)
        f_zero = math.sqrt(m2_esp / m0_esp) / (2.0 * math.pi)
        n_e = max(2.0, 2.0 * f_zero * dur)
        s = math.sqrt(2.0 * math.log(n_e))
        fator_pico = s + 0.5772156 / s                     # Davenport

        return a_rms * fator_pico * 100.0, {
            "r_efetiva_km": r_km, "fc_hz": fc, "duracao_s": dur, "fator_pico": fator_pico}

    # ------------------------------------------------------------------
    def estimar_pga(self, mw, r_hipocentral_km, vs30, dsigma_pa=None,
                    profundidade_km=None, r_rutura_km=None):
        """r_rutura_km: distância à rutura, se conhecida (melhor para sismos grandes).
        profundidade_km: se > 35 km o sismo está fora do domínio (aviso)."""
        r_usada = max(1.0, r_rutura_km) if r_rutura_km else r_hipocentral_km
        rocha, det = self.pga_rocha(mw, r_usada, dsigma_pa)
        avisos = []
        if profundidade_km is not None and profundidade_km > 35:
            avisos.append("sismo profundo (>35 km): modelo não validado, tende a subestimar")
        if not 4.0 <= mw <= 6.5:
            avisos.append("Mw fora de 4-6.5: incerteza maior")
        if r_usada > 100:
            avisos.append("distância > 100 km: incerteza maior")
        final, linear = self.fator_solo(vs30, rocha / 980.665)
        pga = rocha * final
        return {
            "versao": self.version, "mw": mw, "r_hipocentral_km": r_hipocentral_km,
            "vs30": vs30, **det,
            "pga_rocha_cm_s2": rocha,
            "fator_solo": final, "fator_solo_linear": linear,
            "efeito_nao_linear": final < linear,
            "pga_cm_s2": pga, "pga_g": pga / 980.665,
            "distancia_usada_km": r_usada, "avisos": avisos,
        }

    # ------------------------------------------------------------------
    def residuos(self, registos, dsigma_pa=None):
        """registos: lista de dicts com mw, dist, vs30, obs (cm/s²).
        Devolve lista de resíduos ln(obs) - ln(sim)."""
        return [math.log(r["obs"]) - math.log(
                    self.estimar_pga(r["mw"], r["dist"], r["vs30"], dsigma_pa,
                                     r_rutura_km=r.get("rup"))["pga_cm_s2"])
                for r in registos]

    def calibrar_dsigma(self, registos, minimo=0.3e6, maximo=60e6, iteracoes=18):
        """Δσ que deixa a média dos resíduos mais perto de zero (bissecção:
        o PGA cresce sempre com Δσ). Usar com MUITOS registos, nunca com um só."""
        lo, hi = math.log(minimo), math.log(maximo)
        for i in range(iteracoes):
            meio = (lo + hi) / 2.0
            media = float(np.mean(self.residuos(registos, math.exp(meio))))
            print(f"   calibração {i+1}/{iteracoes}: Δσ = {math.exp(meio)/1e6:6.2f} MPa"
                  f" | resíduo médio {media:+.3f}", flush=True)
            if media > 0:      # modelo subestima -> precisa de Δσ maior
                lo = meio
            else:
                hi = meio
        ds = math.exp((lo + hi) / 2.0)
        res = self.residuos(registos, ds)
        dp = float(np.std(res, ddof=1)) if len(res) > 1 else float("nan")
        return {"dsigma_pa": ds, "media_residuos": float(np.mean(res)), "desvio_padrao": dp}


# ======================================================================


# ======================================================================
# Interface Streamlit
# ======================================================================
SIGMA = 0.92            # desvio-padrão (ln) no domínio validado
FATOR = math.exp(SIGMA)

SOLOS = {
    "Rocha firme (VS30 = 760 m/s)": 760.0,
    "Rocha branda / solo muito rígido (VS30 = 500 m/s)": 500.0,
    "Solo rígido (VS30 = 360 m/s)": 360.0,
    "Solo médio (VS30 = 270 m/s)": 270.0,
    "Solo mole (VS30 = 180 m/s)": 180.0,
    "Solo muito mole (VS30 = 150 m/s)": 150.0,
    "Outro valor…": None,
}


@st.cache_resource
def obter_motor(nao_linear):
    return MMSDEngine(nao_linear=nao_linear)


def main():
    st.set_page_config(page_title="MMSD v3.2.7 – Estimativa de PGA", page_icon="🌍", layout="wide")
    st.title("MMSD v3.2.7 — Estimativa rápida da aceleração do solo")
    st.caption("Modelo físico (Brune + RVT) com amplificação de solo · Autor: Jamaico Silva Ribeiro · "
               "Código MIT · Ferramenta experimental e educativa")

    with st.sidebar:
        st.header("Dados do sismo")
        mw = st.slider("Magnitude (Mw)", 3.0, 7.5, 5.5, 0.1)
        tipo_dist = st.radio("Tipo de distância", ["Hipocentral", "À rutura (se conhecida)"])
        dist = st.number_input("Distância (km)", min_value=1.0, max_value=300.0, value=20.0, step=1.0)
        prof = st.number_input("Profundidade do sismo (km)", min_value=0.0, max_value=700.0,
                               value=10.0, step=1.0)
        st.header("Local")
        solo_nome = st.selectbox("Tipo de solo", list(SOLOS.keys()), index=4)
        vs30 = SOLOS[solo_nome]
        if vs30 is None:
            vs30 = st.number_input("VS30 (m/s)", min_value=90.0, max_value=3000.0, value=300.0, step=10.0)
        nao_linear = st.checkbox("Correção de não-linearidade do solo", value=True)

    motor = obter_motor(nao_linear)
    rup = dist if tipo_dist.startswith("À rutura") else None
    hipocentral = rup is None
    if hipocentral and dist < prof:
        st.warning(f"⚠️ A distância hipocentral ({dist:.0f} km) não pode ser menor do que a "
                   f"profundidade ({prof:.0f} km), porque é medida até ao foco do sismo. "
                   f"Foi usada a distância mínima possível: {prof:.0f} km.")
        dist = prof
    try:
        r = motor.estimar_pga(mw, dist, vs30, profundidade_km=prof, r_rutura_km=rup)
    except ValueError as e:
        st.error(str(e))
        return
    rocha = r["pga_rocha_cm_s2"]

    aba1, aba2, aba3 = st.tabs(["Resultado", "Explorar", "Sobre o modelo"])

    # ---------------- Resultado ----------------
    with aba1:
        c1, c2, c3, c4 = st.columns(4)
        c1.metric("PGA estimada", f"{r['pga_cm_s2']:.1f} cm/s²")
        c2.metric("Em g", f"{r['pga_g']:.3f} g")
        c3.metric("Fator de solo", f"{r['fator_solo']:.2f}×",
                  help="Quanto o solo amplifica em relação à rocha (VS30 = 760 m/s)")
        c4.metric("Em rocha", f"{rocha:.1f} cm/s²")

        lo, hi = r["pga_cm_s2"] / FATOR, r["pga_cm_s2"] * FATOR
        st.info(f"**Intervalo provável (±1σ):** {lo:.1f} a {hi:.1f} cm/s² "
                f"({lo/980.665:.3f} a {hi/980.665:.3f} g). Cerca de 2 em cada 3 registos reais "
                f"ficam dentro de um fator {FATOR:.1f} da estimativa.")

        if r["efeito_nao_linear"]:
            st.write(f"🔸 Não-linearidade ativa: o solo amplifica {r['fator_solo']:.2f}× em vez de "
                     f"{r['fator_solo_linear']:.2f}× (abalo forte em solo mole).")
        for a in r["avisos"]:
            st.warning(f"⚠️ {a.capitalize()}")
        if not r["avisos"]:
            st.success("✅ Dentro do domínio validado (sismo crustal, Mw 4–6,5, distância ≤ 100 km).")

        with st.expander("Detalhes do cálculo"):
            st.write({
                "Distância efetiva (km)": round(r["r_efetiva_km"], 2),
                "Frequência de canto fc (Hz)": round(r["fc_hz"], 3),
                "Duração (s)": round(r["duracao_s"], 2),
                "Fator de pico": round(r["fator_pico"], 3),
                "Δσ (MPa)": motor.dsigma_pa / 1e6,
            })

    # ---------------- Explorar ----------------
    with aba2:
        st.subheader("Como a aceleração diminui com a distância")
        st.caption(f"Mw {mw:.1f}: rocha firme comparada com o solo escolhido (VS30 = {vs30:.0f} m/s).")
        d_min = max(1.0, prof) if hipocentral else 1.0
        dists = np.unique(np.round(np.logspace(np.log10(d_min), np.log10(max(200.0, d_min * 2)), 40), 1))
        curva_rocha, curva_solo = [], []
        for d in dists:
            curva_rocha.append(motor.estimar_pga(mw, float(d), 760.0)["pga_cm_s2"])
            curva_solo.append(motor.estimar_pga(mw, float(d), vs30)["pga_cm_s2"])
        df = pd.DataFrame({"Distância (km)": dists,
                           "Rocha firme (cm/s²)": curva_rocha,
                           f"Solo escolhido (cm/s²)": curva_solo}).set_index("Distância (km)")
        st.line_chart(df)

        st.subheader("Como a aceleração cresce com a magnitude")
        st.caption(f"Distância {dist:.0f} km, VS30 = {vs30:.0f} m/s.")
        mags = np.round(np.arange(3.0, 7.51, 0.1), 1)
        df2 = pd.DataFrame({"Mw": mags,
                            "PGA (cm/s²)": [motor.estimar_pga(float(m), dist, vs30)["pga_cm_s2"] for m in mags]
                            }).set_index("Mw")
        st.line_chart(df2)

        st.subheader("Experimenta")
        st.markdown(
            "- Muda o **tipo de solo** e vê quanto o abalo aumenta em solo mole.\n"
            "- Passa de **Mw 5 para Mw 6**: o abalo não aumenta 10×. Porquê?\n"
            "- Põe a **profundidade acima de 35 km** e lê o aviso.\n"
            "- Compara **10 km e 100 km** para o mesmo sismo.")

    # ---------------- Sobre ----------------
    with aba3:
        st.subheader("O que é")
        st.markdown(
            "O MMSD estima a **aceleração de pico do solo (PGA)** para um sismo já ocorrido ou "
            "hipotético. **Não prevê sismos.** Usa o modelo de fonte de Brune, a Teoria das Vibrações "
            "Aleatórias (RVT) e uma amplificação de solo (760/VS30)^γ, com γ = 0,43.")
        st.subheader("Validação (ESM flatfile 2018)")
        st.markdown(
            "| Conjunto de teste | σ (ln) |\n|---|---|\n"
            "| Todos os registos | 1,02 |\n"
            "| Sismos crustais, Mw de tensor momento | **0,92** |\n"
            "| + distância ≤ 100 km | 0,87 |\n"
            "| + VS30 medido | 0,85 |\n\n"
            "Calibrado com metade dos sismos e testado com a outra metade. Δσ = 17 MPa.")
        st.subheader("Limites")
        st.markdown(
            "- Validado para sismos crustais (≤ 35 km de profundidade), Mw 4–6,5, até 100 km.\n"
            "- Subestima muito perto da falha (< 10 km) e sismos profundos.\n"
            "- **Não serve para projeto de estruturas** (usar o Eurocódigo 8) nem para decisões "
            "de proteção civil.")
        st.caption("Dados de validação: Lanzano et al. (2018), Engineering Strong Motion Database (ESM) "
                   "flatfile, INGV, https://doi.org/10.13127/esm/flatfile.1.0")


if __name__ == "__main__":
    main()
