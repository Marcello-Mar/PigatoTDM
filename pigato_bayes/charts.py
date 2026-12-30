"""Grafici Plotly con sfondo chiaro fisso (leggibili anche con browser in tema scuro)."""

import numpy as np
import plotly.graph_objects as go

from .pk_engine import conc

INK = '#0E2C52'
WINE = '#AE7E22'
FAINT = '#64748B'
DANGER = '#B23A2E'
OK = '#1F6E4A'

LAYOUT = dict(
    plot_bgcolor='#FFFFFF', paper_bgcolor='#FFFFFF',
    font=dict(color='#1F2937', size=13, family='IBM Plex Sans, sans-serif'),
    xaxis=dict(color='#1F2937', gridcolor='#E5E7EB', linecolor='#9CA3AF', automargin=True,
               title=dict(standoff=8)),
    yaxis=dict(color='#1F2937', gridcolor='#E5E7EB', linecolor='#9CA3AF', automargin=True,
               title=dict(standoff=10), rangemode='tozero'),
    hovermode="x unified",
    # legenda sotto il grafico: in alto si sovrappone alla barra degli strumenti
    # e su telefono occupa quattro righe sopra la curva
    legend=dict(orientation="h", yanchor="top", y=-0.22, xanchor="left", x=0, font=dict(color='#1F2937', size=12)),
    separators=', ',           # virgola decimale, come nel resto dell'app
    margin=dict(l=60, r=16, t=24, b=24),
    height=440,
)


def _etichetta(fig, val, testo, col, log=False, sopra=True):
    # sull'asse logaritmico le annotazioni vogliono l'esponente, le forme il valore
    fig.add_annotation(x=0.01, xref="paper", y=float(np.log10(val)) if log else val, yref="y", text=testo,
                       showarrow=False, xanchor="left", yanchor="bottom" if sopra else "top",
                       font=dict(color=col, size=11), bgcolor="rgba(255,255,255,0.8)")


def _soglia(fig, val, etich, col, log=False):
    """Linea orizzontale con etichetta dentro l'area del grafico (a sinistra, sopra la linea)."""
    fig.add_hline(y=val, line_dash="dashdot", line_color=col, line_width=1.5)
    _etichetta(fig, val, etich, col, log)


def _passo_ore(t_fine):
    """Tacche dell'asse dei tempi su multipli di 6, 12 o 24 h."""
    for p in (6, 12, 24, 48, 72, 168, 336):
        if t_fine / p <= 12:
            return p
    return 672


def prosegui(storia, dose, tau, tinf, inizio, fine):
    """Dosi uguali ogni `tau` ore da `inizio`, fino a `fine` esclusa."""
    n = max(0, int(np.ceil((fine - inizio) / tau - 1e-9)))
    return [{'ore': inizio + i * tau, 'dose': dose, 'tinf': tinf} for i in range(n)]


def profilo(nome_farmaco, storia, livelli, par_ind, par_pop, t_inf, t_ultimo_storico=-1,
            soglie=None, t_fine=None, log=False, fascia=None, proposta=None, tau_att=24.0):
    """
    soglie: [(valore, etichetta, colore)]; fascia: (basso, alto, etichetta).
    proposta: {'dose', 'tau', 'inizio', 'testo'}. Con la proposta il grafico prosegue di almeno 48 h:
    Popolazione e MAP continuano con l'ultima dose ogni `tau_att` ore, la terza curva con il regime
    proposto.
    """
    t_last = max([s['ore'] for s in storia] + [l['ore'] for l in livelli] + [0])
    t_fine = t_fine or (t_last + 24)
    s_att, s_pro, t_pro = storia, None, None
    if proposta:
        ultima = storia[-1]
        t_att = max(ultima['ore'] + tau_att, t_last)
        inizio = max(proposta['inizio'], t_last)
        t_pro = min(t_att, inizio)
        t_fine = max(t_fine, t_pro + 48, inizio + proposta['tau'])
        s_att = list(storia) + prosegui(storia, ultima['dose'], tau_att, ultima['tinf'], t_att, t_fine)
        s_pro = list(storia) + prosegui(storia, proposta['dose'], proposta['tau'], ultima['tinf'], inizio, t_fine)
    # agli istanti di dose e di fine infusione la curva ha un angolo: la griglia li contiene
    angoli = [x for s in list(s_att) + list(s_pro or []) for x in (s['ore'], s['ore'] + (s.get('tinf') or t_inf))]
    tg = np.unique(np.concatenate([np.linspace(0, t_fine, 900), [x for x in angoli if 0 <= x <= t_fine]]))
    c_ind = conc(par_ind, s_att, tg, t_inf)
    c_pop = conc(par_pop, s_att, tg, t_inf)
    c_pro = conc(par_ind, s_pro, tg, t_inf) if s_pro else None
    ymax = float(max([c_ind.max(), c_pop.max()] + ([c_pro.max()] if s_pro else []) + [l['conc'] for l in livelli] + [1]))
    base = 0.0
    if log:
        # lo zero non sta su una scala logaritmica: si parte dalla potenza di 10 sotto la valle più
        # bassa del paziente, al massimo quattro decadi sotto il picco
        dopo = tg > storia[0]['ore'] + (storia[0].get('tinf') or t_inf)
        minimi = [float(c_ind[dopo].min())] if dopo.any() else []
        minimi += [l['conc'] for l in livelli if l['conc'] > 0] + [v for v, _, _ in (soglie or [])]
        base = max(10.0 ** np.floor(np.log10(max(min(minimi + [ymax]), 1e-12))), ymax * 1e-4)

    def visibili(c):
        return np.where(c >= base, c, np.nan) if log else c

    fig = go.Figure()
    if fascia:
        fig.add_hrect(y0=fascia[0], y1=fascia[1], fillcolor=OK, opacity=0.10, layer="below", line_width=0)
    hover = '%{y:.3~g} mg/L'
    fig.add_trace(go.Scatter(x=tg, y=visibili(c_pop), mode='lines', name='Popolazione', hovertemplate=hover,
                             line=dict(dash='dash', color=FAINT, width=2)))
    fig.add_trace(go.Scatter(x=tg, y=visibili(c_ind), mode='lines', name='Paziente (MAP)', hovertemplate=hover,
                             line=dict(color=INK, width=3)))
    if s_pro:
        dopo = tg >= t_pro
        fig.add_trace(go.Scatter(x=tg[dopo], y=visibili(c_pro)[dopo], mode='lines',
                                 name=f"Proposta: {proposta['testo']}", hovertemplate=hover,
                                 line=dict(dash='dash', color=OK, width=3)))
        fig.add_vline(x=t_pro, line_color='#9CA3AF', line_width=1)
        fig.add_annotation(x=t_pro, y=1, yref="paper", text="Proiezione (MAP: regime attuale)", showarrow=False, xanchor="left",
                           yanchor="bottom", font=dict(color='#475569', size=11))
    if t_ultimo_storico >= 0:
        fig.add_vrect(x0=0, x1=t_ultimo_storico, fillcolor="#6EA8D8", opacity=0.08, layer="below", line_width=0)
    xs, ys = [], []
    for s in storia:
        xs += [s['ore'], s['ore'], None]
        ys += [base, ymax, None]
    fig.add_trace(go.Scatter(x=xs, y=ys, mode='lines', name='Dosi', hoverinfo='skip',
                             line=dict(color='#475569', dash='dot', width=1)))
    if livelli:
        fig.add_trace(go.Scatter(
            x=[l['ore'] for l in livelli], y=[l['conc'] for l in livelli], mode='markers', name='Livelli misurati',
            marker=dict(symbol='diamond', size=12, color=WINE, line=dict(width=1, color='white')),
            text=[(f" ({l['nota']})" if l.get('nota') else "") for l in livelli],
            hovertemplate='%{y:.3~g} mg/L%{text}'))
    for (val, etich, col) in (soglie or []):
        _soglia(fig, val, etich, col, log)
    if fascia:
        _etichetta(fig, fascia[1], fascia[2], OK, log, sopra=False)
    fig.update_layout(xaxis_title_text="Ore dalla prima dose", yaxis_title_text=f"{nome_farmaco} (mg/L)", **LAYOUT)
    fig.update_xaxes(dtick=_passo_ore(t_fine), hoverformat='.1f', ticksuffix=' h', range=[0, t_fine])
    if log:
        alto = max([ymax] + [v for v, _, _ in (soglie or [])] + ([fascia[1]] if fascia else []))
        fig.update_yaxes(type='log', range=[float(np.log10(base)), float(np.log10(alto * 1.3))], dtick=1)
    return fig


def forecast(nome_farmaco, tg, cg, soglia, storia, t_nuove=None, etichetta_soglia=None):
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=tg, y=cg, mode='lines', name='Proiezione',
                             hovertemplate='%{y:.3~g} mg/L', line=dict(color=INK, width=2.5)))
    _soglia(fig, soglia, etichetta_soglia or f"Soglia {soglia:.2f} mg/L".replace('.', ','), DANGER)
    ymax = float(max(cg.max(), soglia) if len(cg) else soglia)
    xs, ys = [], []
    for s in storia:
        xs += [s['ore'], s['ore'], None]
        ys += [0, ymax, None]
    fig.add_trace(go.Scatter(x=xs, y=ys, mode='lines', name='Dosi', hoverinfo='skip',
                             line=dict(color=FAINT, dash='dot', width=1)))
    for t in (t_nuove or []):
        fig.add_vline(x=t, line_dash="dash", line_color=OK)
    fig.update_layout(xaxis_title_text="Ore dalla prima dose", yaxis_title_text=f"{nome_farmaco} (mg/L)", **LAYOUT)
    return fig
