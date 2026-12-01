"""
MMSD v3.2.7 COMPLETO - motor RVT + validação com dados reais (um só ficheiro)
Autor: Jamaico Silva Ribeiro | Licença: MIT

No IDLE: abrir este ficheiro e usar Run -> Run Module.
  1) Mostra a tabela de testes (8 cenários).
  2) Pergunta o nome do CSV do ESM (Enter para sair) e faz a validação.
O CSV deve estar na mesma pasta que este ficheiro.

Validação (ESM flatfile 2018; sismos divididos em treino/teste):
  Todos os registos (15 958):                 sigma ~1.02
  Domínio válido (crustais <= 35 km, Mw de tensor momento, 5 602 registos de teste):
                                              sigma ~0.92 | tau ~0.58 | phi ~0.80
  Domínio válido + distância <= 100 km:       sigma ~0.87
  Domínio válido + VS30 medido:               sigma ~0.85
Parte grande do erro vinha dos dados de entrada (magnitudes pouco fiáveis,
sismos profundos), não do modelo físico.
Domínio recomendado: sismos crustais (profundidade <= 35 km), Mw 4-6.5,
distância até 100 km. Usar distância de rutura quando conhecida.
"""

import csv
import math
import sys
import time
import numpy as np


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
def executar_suite_testes():
    motor = MMSDEngine()
    cenarios = [
        ("Caso Base ESM (Solo Macio)", 4.4, 9.45, 190.0, 17.53),
        ("Rocha Firme (Referência)", 4.4, 9.45, 760.0, None),
        ("Campo Próximo", 5.0, 2.00, 250.0, None),
        ("Limiar Mw 5.50", 5.50, 15.00, 360.0, None),
        ("Limiar Mw 5.51", 5.51, 15.00, 360.0, None),
        ("Grande Sismo (Mw 6.5)", 6.5, 15.00, 360.0, None),
        ("Extremo próximo, solo macio", 7.2, 10.00, 150.0, None),
        ("Campo Distante (50 km)", 5.5, 50.00, 270.0, None),
    ]
    print("=" * 84)
    print(f" MMSD v{motor.version} (RVT) - Δσ = {motor.dsigma_pa/1e6:.1f} MPa (calibrado: ESM 2018, sismos crustais)")
    print("=" * 84)
    print(f"{'Cenário':<29} | {'VS30':>5} | {'Solo':>5} | {'NL':>3} | {'PGA cm/s²':>10} | {'PGA g':>7} | {'ms':>5}")
    print("-" * 84)
    for nome, mw, d, vs30, obs in cenarios:
        t0 = time.perf_counter()
        r = motor.estimar_pga(mw, d, vs30)
        ms = (time.perf_counter() - t0) * 1000
        nl = "sim" if r["efeito_nao_linear"] else "-"
        print(f"{nome:<29} | {vs30:>5.0f} | {r['fator_solo']:>5.3f} | {nl:>3} | "
              f"{r['pga_cm_s2']:>10.2f} | {r['pga_g']:>7.4f} | {ms:>5.2f}")
        if obs:
            print(f"   -> observado {obs} cm/s² | resíduo ln(obs/sim) = "
                  f"{math.log(obs / r['pga_cm_s2']):+.3f}")
    print("=" * 84)
    print(" Validação com dados reais: ver pergunta abaixo.")


# Nomes possíveis de cada coluna (o primeiro que existir é usado)
COLUNAS = {
    "id":    ["record_id", "esm_record_id", "event_id", "id", "registo"],
    "mw":    ["mw", "emec_mw", "magnitude_mw", "magnitude", "ev_mw"],
    "hypo":  ["hypo_dist", "hypocentral_distance", "r_hipocentral", "distancia_hipocentral", "rhypo"],
    "epi":   ["epi_dist", "epicentral_distance", "distancia_epicentral", "repi"],
    "depth": ["ev_depth_km", "depth", "profundidade", "depth_km"],
    "rup":   ["rup_dist", "rrup", "distancia_rutura"],
    "late":  ["late_triggered_flag_01"],
    "mwref": ["mw_ref"],
    "vs30":  ["vs30_m_sec", "vs30", "vs30_ms", "vs30_m_s"],
    "vs30b": ["vs30_m_sec_wa", "vs30_wa"],                   # alternativa (topografia)
    "pga":   ["rotd50_pga", "pga_obs", "pga", "pga_cm_s2"],
    "pga_u": ["u_pga"],                                       # componentes horizontais
    "pga_v": ["v_pga"],
}

# Faixas de validade usadas no teste
MW_MIN, MW_MAX = 3.0, 7.5
DIST_MAX_KM = 200.0


def _num(txt):
    try:
        v = float(str(txt).strip().replace(",", "."))
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def _achar(cabecalho, chave):
    baixo = {c.strip().lower(): c for c in cabecalho}
    for nome in COLUNAS[chave]:
        if nome in baixo:
            return baixo[nome]
    return None


def ler_registos(caminho):
    with open(caminho, newline="", encoding="utf-8-sig", errors="replace") as fh:
        amostra = fh.read(20000)
        fh.seek(0)
        try:
            sep = csv.Sniffer().sniff(amostra, delimiters=";,\t").delimiter
        except csv.Error:
            sep = ";" if amostra.count(";") > amostra.count(",") else ","
        leitor = csv.DictReader(fh, delimiter=sep)
        cab = leitor.fieldnames or []
        col = {k: _achar(cab, k) for k in COLUNAS}

        print(f"Separador: '{sep}' | colunas encontradas:")
        for k, v in col.items():
            if v:
                print(f"   {k:<6} -> {v}")
        if not col["mw"] or not (col["hypo"] or col["epi"]) or not (col["vs30"] or col["vs30b"]) \
                or not (col["pga"] or (col["pga_u"] and col["pga_v"])):
            print("\nERRO: faltam colunas obrigatórias (Mw, distância, VS30, PGA).")
            print("Colunas no ficheiro:", ", ".join(cab))
            sys.exit(1)

        regs, brutos, motivos = [], 0, {}
        # metadados a exportar (tudo exceto ordenadas espectrais e componentes)
        import re
        extra_cols = [c for c in cab
                      if not re.search(r"_t\d", c.lower())
                      and not re.match(r"^(u|v|w|rotd\d+)_", c.lower())]
        with open("colunas_flatfile.txt", "w", encoding="utf-8") as fc_:
            fc_.write("\n".join(cab))

        def rejeita(m):
            motivos[m] = motivos.get(m, 0) + 1

        for i, linha in enumerate(leitor, start=1):
            brutos += 1
            mw = _num(linha.get(col["mw"]))
            # distância hipocentral: direta, ou epicentral + profundidade
            dist = _num(linha.get(col["hypo"])) if col["hypo"] else None
            if dist is None and col["epi"]:
                epi = _num(linha.get(col["epi"]))
                dep = _num(linha.get(col["depth"])) if col["depth"] else None
                if epi is not None and dep is not None:
                    dist = math.hypot(epi, dep)
            vs30 = _num(linha.get(col["vs30"])) if col["vs30"] else None
            vs30_fonte = "medido"
            if vs30 is None and col["vs30b"]:
                vs30 = _num(linha.get(col["vs30b"]))
                vs30_fonte = "topografia"
            pga = _num(linha.get(col["pga"])) if col["pga"] else None
            if pga is None and col["pga_u"] and col["pga_v"]:
                u, v = _num(linha.get(col["pga_u"])), _num(linha.get(col["pga_v"]))
                if u and v and u > 0 and v > 0:
                    pga = math.sqrt(abs(u) * abs(v))      # média geométrica
            pga = abs(pga) if pga is not None else None

            dep = _num(linha.get(col["depth"])) if col["depth"] else None
            rup = _num(linha.get(col["rup"])) if col["rup"] else None
            late = _num(linha.get(col["late"])) if col["late"] else None
            mwref = str(linha.get(col["mwref"], "")).strip() if col["mwref"] else ""
            if dep is not None and dep > 35:
                rejeita("sismo profundo > 35 km (fora do domínio)"); continue
            if late == 1:
                rejeita("registo com início em falta (late trigger)"); continue
            if None in (mw, dist, vs30, pga):
                rejeita("dados em falta"); continue
            if not MW_MIN <= mw <= MW_MAX:
                rejeita(f"Mw fora de {MW_MIN}-{MW_MAX}"); continue
            if not 0 < dist <= DIST_MAX_KM:
                rejeita(f"distância > {DIST_MAX_KM:.0f} km"); continue
            if vs30 <= 0 or pga <= 0:
                rejeita("VS30 ou PGA inválido"); continue
            rid = linha.get(col["id"], "") if col["id"] else ""
            regs.append({"id": rid or f"linha_{i}", "mw": mw, "dist": dist, "vs30": vs30, "obs": pga,
                         "vs30_fonte": vs30_fonte, "rup": rup, "mwref": mwref,
                         "extra": [str(linha.get(c, "")).strip() for c in extra_cols]})
    ler_registos.extra_cols = extra_cols

    print(f"\nLinhas no CSV: {brutos} | registos válidos: {len(regs)}")
    for m, n in motivos.items():
        print(f"   excluídos ({m}): {n}")
    if regs:
        mediana = float(np.median([r["obs"] for r in regs]))
        if mediana < 0.5:
            print("\nAVISO: PGA mediano muito baixo. O ficheiro pode estar em g ou m/s², "
                  "e o modelo espera cm/s². Confirma as unidades.")
    return regs


def tau_phi(regs, res):
    """Variância entre sismos (τ) e dentro do sismo (φ), com correção para
    sismos com poucos registos."""
    grupos = {}
    for r, x in zip(regs, res):
        grupos.setdefault(r["id"], []).append(x)
    if len(grupos) < 2:
        return float("nan"), float("nan")
    medias = np.array([np.mean(v) for v in grupos.values()])
    ns = np.array([len(v) for v in grupos.values()])
    ss = sum(((np.array(v) - np.mean(v)) ** 2).sum() for v in grupos.values())
    gl = len(res) - len(grupos)
    phi2 = ss / gl if gl > 0 else float("nan")
    tau2 = np.var(medias, ddof=1) - np.mean(phi2 / ns)
    return math.sqrt(max(tau2, 0.0)), math.sqrt(phi2)


def resumo_por_faixa(regs, res, chave, limites, nome):
    print(f"\n  Resíduo por {nome}:")
    print(f"   {'faixa':<16} {'n':>5} {'média':>8} {'σ':>7}")
    for a, b in zip(limites[:-1], limites[1:]):
        sel = [x for r, x in zip(regs, res) if a <= r[chave] < b]
        if sel:
            dp = np.std(sel, ddof=1) if len(sel) > 1 else float("nan")
            print(f"   {f'{a:g} – {b:g}':<16} {len(sel):>5} {np.mean(sel):>+8.3f} {dp:>7.3f}")


def main(caminho=None):
    if caminho:
        calibrar = input("Calibrar Δσ com estes dados? (s/n): ").strip().lower().startswith("s")
    elif len(sys.argv) >= 2:
        caminho = sys.argv[1]
        calibrar = "--calibrar" in sys.argv
    else:
        # Modo IDLE: pergunta o ficheiro (pode arrastar o ficheiro para a janela)
        caminho = input("Nome ou caminho do ficheiro CSV: ").strip().strip('"')
        calibrar = input("Calibrar Δσ com estes dados? (s/n): ").strip().lower().startswith("s")

    regs = ler_registos(caminho)
    n = len(regs)
    if n == 0:
        sys.exit("Nenhum registo válido.")
    n_eventos = len({(round(r["mw"], 2)) for r in regs})
    if n < 30:
        print(f"\nAVISO: só {n} registos. Para conclusões fiáveis usa 30 ou mais, de vários sismos.")

    motor = MMSDEngine()
    if calibrar:
        if n < 30:
            print("Calibração com tão poucos registos não é fiável; feita só como indicação.")
        cal = motor.calibrar_dsigma(regs)
        motor.dsigma_pa = cal["dsigma_pa"]
        print(f"\nΔσ calibrado: {cal['dsigma_pa']/1e6:.2f} MPa")

    t0 = time.perf_counter()
    sims = [motor.estimar_pga(r["mw"], r["dist"], r["vs30"], r_rutura_km=r.get("rup")) for r in regs]
    ms = (time.perf_counter() - t0) * 1000
    res = [math.log(r["obs"]) - math.log(s["pga_cm_s2"]) for r, s in zip(regs, sims)]

    media = float(np.mean(res))
    dp = float(np.std(res, ddof=1)) if n > 1 else float("nan")
    print("\n" + "=" * 56)
    print(f"  RELATÓRIO MMSD v{motor.version}  (Δσ = {motor.dsigma_pa/1e6:.2f} MPa)")
    print("=" * 56)
    print(f"  Registos: {n}  (magnitudes distintas: ~{n_eventos})")
    print(f"  Resíduo médio ln(obs/sim): {media:+.3f}   (fator {math.exp(media):.2f}x)")
    print(f"  Desvio-padrão σ:           {dp:.3f}")
    print("  Leitura: média > 0 = modelo subestima; < 0 = sobrestima.")
    print("  Referência (não verificada): modelos publicados têm σ de ~0,6 a 0,8 (ln).")
    t, ph = tau_phi(regs, res)
    print(f"  Entre sismos τ: {t:.3f}   |   dentro do sismo φ: {ph:.3f}")
    bons = ("RCMT-INGV", "INGV-webservice", "INGV-CNT_Seismic_Bulletin", "Global_CMT", "USGS-webservice")
    sel = [i for i, r in enumerate(regs) if r.get("mwref") in bons]
    if len(sel) > 30:
        rs = [res[i] for i in sel]
        t2, ph2 = tau_phi([regs[i] for i in sel], rs)
        print(f"  Só Mw de tensor momento ({len(sel)} registos): média {np.mean(rs):+.3f}"
              f" | σ {np.std(rs, ddof=1):.3f} | τ {t2:.3f} | φ {ph2:.3f}")
    resumo_por_faixa(regs, res, "mw", [3, 4, 5, 6, 7, 7.6], "magnitude (Mw)")
    resumo_por_faixa(regs, res, "dist", [0, 10, 30, 60, 100, 201], "distância (km)")
    resumo_por_faixa(regs, res, "vs30", [0, 180, 360, 800, 5000], "VS30 (m/s)")
    print(f"\n  Tempo de cálculo: {ms:.1f} ms ({ms/n:.2f} ms por registo)")
    print("=" * 56)

    with open("residuos_mmsd.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter=";")
        extra = getattr(ler_registos, "extra_cols", [])
        w.writerow(["id", "mw", "dist_hipo_km", "vs30", "vs30_fonte", "pga_obs", "pga_sim", "residuo_ln"]
                   + ["meta_" + c for c in extra])
        for r, s, x in zip(regs, sims, res):
            w.writerow([r["id"], r["mw"], round(r["dist"], 2), r["vs30"], r.get("vs30_fonte", ""),
                        r["obs"], round(s["pga_cm_s2"], 3), round(x, 4)] + r.get("extra", []))
    print("  Resultados gravados em residuos_mmsd.csv")


if __name__ == "__main__":
    executar_suite_testes()
    print()
    if len(sys.argv) < 2:
        print("Para validar com dados reais, escreve o nome do CSV.")
        print("(Carrega só Enter para sair.)")
        nome = input("Nome ou caminho do ficheiro CSV: ").strip().strip('"')
        if nome:
            main(nome)
    else:
        main()
