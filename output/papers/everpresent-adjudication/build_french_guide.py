#!/usr/bin/env python3
"""Build the French high-school-level guide to the Everpresent Lambda result."""

from __future__ import annotations

import math
from pathlib import Path

import reportlab
from reportlab.lib.colors import Color, HexColor, white
from reportlab.lib.enums import TA_CENTER, TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.utils import ImageReader
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas
from reportlab.platypus import Paragraph


ROOT = Path(__file__).resolve().parents[3]
OUTPUT = ROOT / "output/pdf/everpresent-lambda-guide-terminale-fr.pdf"
HERO = ROOT / "output/papers/everpresent-adjudication/assets/everpresent-lambda-six-universes.jpg"

PAGE_W, PAGE_H = A4
MARGIN = 46

INK = HexColor("#191C24")
MUTED = HexColor("#606775")
PAPER = HexColor("#F6F1E8")
WHITE = HexColor("#FFFEFA")
BLUE = HexColor("#376FA6")
BLUE_SOFT = HexColor("#DDEAF3")
CORAL = HexColor("#D86554")
CORAL_SOFT = HexColor("#F4DCD6")
GREEN = HexColor("#3B7D69")
GREEN_SOFT = HexColor("#DDEBE4")
GOLD = HexColor("#D8A63A")
GOLD_SOFT = HexColor("#F4E8C4")
GRID = HexColor("#D7D0C5")


def first_existing(*paths: Path) -> Path:
    for path in paths:
        if path.exists():
            return path
    raise FileNotFoundError(f"No usable font found among: {paths}")


def register_fonts() -> None:
    mac_fonts = Path("/System/Library/Fonts/Supplemental")
    reportlab_fonts = Path(reportlab.__file__).resolve().parent / "fonts"
    body = first_existing(
        mac_fonts / "Arial.ttf",
        Path("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"),
        reportlab_fonts / "Vera.ttf",
    )
    body_bold = first_existing(
        mac_fonts / "Arial Bold.ttf",
        Path("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"),
        reportlab_fonts / "VeraBd.ttf",
    )
    heading = first_existing(
        mac_fonts / "Georgia.ttf",
        Path("/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf"),
        reportlab_fonts / "Vera.ttf",
    )
    heading_bold = first_existing(
        mac_fonts / "Georgia Bold.ttf",
        Path("/usr/share/fonts/truetype/dejavu/DejaVuSerif-Bold.ttf"),
        reportlab_fonts / "VeraBd.ttf",
    )
    pdfmetrics.registerFont(TTFont("Arial", body))
    pdfmetrics.registerFont(TTFont("Arial-Bold", body_bold))
    pdfmetrics.registerFont(TTFont("Georgia", heading))
    pdfmetrics.registerFont(TTFont("Georgia-Bold", heading_bold))


register_fonts()

BODY = ParagraphStyle(
    "body",
    fontName="Arial",
    fontSize=10.7,
    leading=15.2,
    textColor=INK,
    alignment=TA_LEFT,
    spaceAfter=0,
)
SMALL = ParagraphStyle(
    "small",
    parent=BODY,
    fontSize=8.5,
    leading=11.5,
    textColor=MUTED,
)
CARD = ParagraphStyle(
    "card",
    parent=BODY,
    fontSize=9.5,
    leading=13.2,
)
CENTER = ParagraphStyle(
    "center",
    parent=BODY,
    alignment=TA_CENTER,
)


def rounded_box(c: canvas.Canvas, x: float, y: float, w: float, h: float, fill, radius=12, stroke=None) -> None:
    c.saveState()
    c.setFillColor(fill)
    c.setStrokeColor(stroke or fill)
    c.roundRect(x, y, w, h, radius, fill=1, stroke=1 if stroke else 0)
    c.restoreState()


def draw_para(c: canvas.Canvas, text: str, x: float, y_top: float, w: float, style=BODY) -> float:
    p = Paragraph(text, style)
    _, h = p.wrap(w, PAGE_H)
    p.drawOn(c, x, y_top - h)
    return y_top - h


def label(c: canvas.Canvas, text: str, x: float, y: float, fill=BLUE) -> None:
    width = pdfmetrics.stringWidth(text.upper(), "Arial-Bold", 7.5) + 18
    rounded_box(c, x, y - 6, width, 18, fill, radius=9)
    c.setFillColor(WHITE)
    c.setFont("Arial-Bold", 7.5)
    c.drawString(x + 9, y, text.upper())


def title(c: canvas.Canvas, kicker: str, heading: str, subheading: str | None = None) -> float:
    label(c, kicker, MARGIN, PAGE_H - 53)
    y = PAGE_H - 88
    c.setFillColor(INK)
    c.setFont("Georgia-Bold", 25)
    for line in heading.split("\n"):
        c.drawString(MARGIN, y, line)
        y -= 30
    if subheading:
        y -= 3
        y = draw_para(c, subheading, MARGIN, y, PAGE_W - 2 * MARGIN, BODY)
    return y - 16


def footer(c: canvas.Canvas, page: int) -> None:
    c.setStrokeColor(GRID)
    c.line(MARGIN, 30, PAGE_W - MARGIN, 30)
    c.setFillColor(MUTED)
    c.setFont("Arial", 7.2)
    c.drawString(MARGIN, 17, "Everpresent Lambda, guide grand public - juillet 2026")
    c.drawRightString(PAGE_W - MARGIN, 17, f"{page} / 8")


def new_page(c: canvas.Canvas, page: int, bg=PAPER) -> None:
    c.setFillColor(bg)
    c.rect(0, 0, PAGE_W, PAGE_H, fill=1, stroke=0)
    if page > 1:
        footer(c, page)


def stat_card(c: canvas.Canvas, x: float, y: float, w: float, value: str, caption: str, fill, accent) -> None:
    rounded_box(c, x, y, w, 70, fill, radius=14)
    c.setFillColor(accent)
    c.setFont("Georgia-Bold", 24)
    c.drawString(x + 14, y + 38, value)
    draw_para(
        c,
        caption,
        x + 14,
        y + 30,
        w - 28,
        ParagraphStyle("stat-caption", parent=SMALL, textColor=HexColor("#BFC7D1")),
    )


def draw_arrow(c: canvas.Canvas, x1: float, y1: float, x2: float, y2: float, color=INK, width=2) -> None:
    c.saveState()
    c.setStrokeColor(color)
    c.setFillColor(color)
    c.setLineWidth(width)
    c.line(x1, y1, x2, y2)
    angle = math.atan2(y2 - y1, x2 - x1)
    size = 7
    pts = []
    for delta in (2.55, -2.55):
        pts.append((x2 + size * math.cos(angle + delta), y2 + size * math.sin(angle + delta)))
    path = c.beginPath()
    path.moveTo(x2, y2)
    path.lineTo(*pts[0])
    path.lineTo(*pts[1])
    path.close()
    c.drawPath(path, fill=1, stroke=0)
    c.restoreState()


def page_cover(c: canvas.Canvas) -> None:
    new_page(c, 1, INK)
    c.setFillColor(BLUE)
    c.circle(PAGE_W - 56, PAGE_H - 58, 72, fill=1, stroke=0)
    c.setFillColor(CORAL)
    c.circle(PAGE_W - 26, PAGE_H - 120, 34, fill=1, stroke=0)
    label(c, "Cosmologie, niveau Terminale", MARGIN, PAGE_H - 54, CORAL)
    c.setFillColor(WHITE)
    c.setFont("Georgia-Bold", 31)
    c.drawString(MARGIN, PAGE_H - 112, "Six univers prometteurs")
    c.drawString(MARGIN, PAGE_H - 150, "face à une règle cosmique")
    draw_para(
        c,
        "Une explication simple de notre test indépendant d'une énergie noire qui fluctue avec le temps.",
        MARGIN,
        PAGE_H - 178,
        PAGE_W - 2 * MARGIN,
        ParagraphStyle("cover", parent=BODY, fontSize=12.2, leading=17, textColor=HexColor("#DDE2E9")),
    )
    img = ImageReader(str(HERO))
    img_w = PAGE_W - 2 * MARGIN
    img_h = img_w / (1672 / 941)
    c.drawImage(img, MARGIN, 270, img_w, img_h, preserveAspectRatio=True, mask="auto")
    c.setFillColor(Color(1, 1, 1, alpha=0.74))
    c.setFont("Arial", 7.2)
    c.drawString(MARGIN + 8, 278, "Illustration conceptuelle générée par IA. Ce n'est pas une courbe de données.")
    gap = 10
    card_w = (PAGE_W - 2 * MARGIN - 2 * gap) / 3
    stat_card(c, MARGIN, 160, card_w, "90 000", "histoires cosmologiques testées", HexColor("#27303E"), WHITE)
    stat_card(c, MARGIN + card_w + gap, 160, card_w, "6", "gagnantes retrouvées deux fois", HexColor("#27303E"), WHITE)
    stat_card(c, MARGIN + 2 * (card_w + gap), 160, card_w, "6 sur 6", "échouent au test combiné avec BAO", HexColor("#27303E"), WHITE)
    rounded_box(c, MARGIN, 77, PAGE_W - 2 * MARGIN, 58, HexColor("#F2E7CB"), radius=14)
    draw_para(
        c,
        "<b>Conclusion en une phrase :</b> les six univers qui imitent bien les supernovae prédisent une règle acoustique beaucoup trop courte. Cela écarte ces six cas, pas toutes les versions possibles du modèle.",
        MARGIN + 16,
        121,
        PAGE_W - 2 * MARGIN - 32,
        CARD,
    )
    c.setFillColor(HexColor("#B8BEC8"))
    c.setFont("Arial", 7.4)
    c.drawString(MARGIN, 38, "Romain Simon - chercheur indépendant - preprint non évalué par les pairs")


def page_lambda(c: canvas.Canvas) -> None:
    new_page(c, 2)
    y = title(
        c,
        "1. Le problème",
        "Et si la constante cosmologique\nn'était pas constante ?",
        "La lettre grecque Lambda, Λ, représente l'énergie noire dans le modèle cosmologique standard.",
    )
    col_w = (PAGE_W - 2 * MARGIN - 18) / 2
    rounded_box(c, MARGIN, y - 170, col_w, 170, WHITE, stroke=GRID)
    rounded_box(c, MARGIN + col_w + 18, y - 170, col_w, 170, WHITE, stroke=GRID)
    c.setFillColor(BLUE)
    c.setFont("Georgia-Bold", 17)
    c.drawString(MARGIN + 16, y - 30, "Le modèle standard")
    c.setFillColor(BLUE)
    c.setLineWidth(4)
    c.line(MARGIN + 22, y - 78, MARGIN + col_w - 22, y - 78)
    draw_para(c, "Λ garde la <b>même valeur</b> pendant toute l'histoire de l'Univers.", MARGIN + 16, y - 105, col_w - 32, CARD)
    c.setFillColor(CORAL)
    c.setFont("Georgia-Bold", 17)
    c.drawString(MARGIN + col_w + 34, y - 30, "Everpresent Λ")
    pts = []
    for i in range(60):
        px = MARGIN + col_w + 40 + i * (col_w - 58) / 59
        py = y - 78 + 18 * math.sin(i * 0.52) + 7 * math.sin(i * 1.43)
        pts.append((px, py))
    path = c.beginPath()
    path.moveTo(*pts[0])
    for pt in pts[1:]:
        path.lineTo(*pt)
    c.setStrokeColor(CORAL)
    c.setLineWidth(3)
    c.drawPath(path, stroke=1, fill=0)
    draw_para(c, "Λ <b>monte, descend et change parfois de signe</b> au fil du temps.", MARGIN + col_w + 34, y - 105, col_w - 32, CARD)
    y2 = y - 196
    rounded_box(c, MARGIN, y2 - 113, PAGE_W - 2 * MARGIN, 113, BLUE_SOFT, radius=15)
    c.setFillColor(BLUE)
    c.setFont("Georgia-Bold", 18)
    c.drawString(MARGIN + 18, y2 - 29, "Pourquoi cette idée est séduisante")
    draw_para(
        c,
        "Aujourd'hui, la densité de matière et celle de l'énergie noire sont du même ordre de grandeur. Dans Everpresent Λ, ce rapprochement ne serait pas un hasard réglé au millimètre : la fluctuation suivrait naturellement la densité ambiante.",
        MARGIN + 18,
        y2 - 48,
        PAGE_W - 2 * MARGIN - 36,
        BODY,
    )
    y3 = y2 - 135
    rounded_box(c, MARGIN, y3 - 145, PAGE_W - 2 * MARGIN, 145, GOLD_SOFT, radius=15)
    c.setFillColor(INK)
    c.setFont("Arial-Bold", 12)
    c.drawString(MARGIN + 18, y3 - 28, "Une idée élégante doit quand même survivre aux mesures")
    draw_para(
        c,
        "Si Λ est présente à toutes les époques, elle ne modifie pas seulement l'accélération récente. Elle change aussi la vitesse d'expansion de l'Univers jeune. C'est précisément là que le test devient difficile.",
        MARGIN + 18,
        y3 - 48,
        PAGE_W - 2 * MARGIN - 36,
        BODY,
    )
    c.setFillColor(GOLD)
    c.setFont("Georgia-Bold", 27)
    c.drawRightString(PAGE_W - MARGIN - 18, y3 - 117, "une idée ≠ une preuve")


def page_method(c: canvas.Canvas) -> None:
    new_page(c, 3)
    y = title(
        c,
        "2. L'expérience numérique",
        "90 000 graines,\n90 000 histoires possibles",
        "Une graine informatique est un numéro qui fixe une suite de nombres aléatoires. Même graine, même histoire cosmologique.",
    )
    steps = [
        ("1", "Choisir une graine", "Elle fixe les fluctuations de Λ."),
        ("2", "Calculer l'Univers", "On obtient une histoire de l'expansion."),
        ("3", "Comparer aux supernovae", "On ajuste les paramètres permis."),
        ("4", "Garder les meilleurs", "Un gagnant fait mieux que la référence."),
    ]
    step_y = y - 52
    box_w = (PAGE_W - 2 * MARGIN - 3 * 10) / 4
    for i, (num, head, body) in enumerate(steps):
        x = MARGIN + i * (box_w + 10)
        rounded_box(c, x, step_y - 136, box_w, 136, WHITE, stroke=GRID)
        c.setFillColor(BLUE if i < 3 else GREEN)
        c.circle(x + 24, step_y - 25, 14, fill=1, stroke=0)
        c.setFillColor(WHITE)
        c.setFont("Arial-Bold", 10)
        c.drawCentredString(x + 24, step_y - 29, num)
        draw_para(c, f"<b>{head}</b>", x + 14, step_y - 52, box_w - 28, CARD)
        draw_para(c, body, x + 14, step_y - 83, box_w - 28, SMALL)
        if i < 3:
            draw_arrow(c, x + box_w + 2, step_y - 66, x + box_w + 8, step_y - 66, MUTED, 1.2)
    funnel_top = step_y - 174
    c.setFillColor(INK)
    c.setFont("Georgia-Bold", 18)
    c.drawString(MARGIN, funnel_top, "Le résultat de la sélection")
    rounded_box(c, MARGIN, funnel_top - 90, PAGE_W - 2 * MARGIN, 64, BLUE_SOFT, radius=14)
    c.setFillColor(BLUE)
    c.setFont("Georgia-Bold", 25)
    c.drawString(MARGIN + 18, funnel_top - 64, "90 000")
    c.setFont("Arial", 9.5)
    c.drawString(MARGIN + 125, funnel_top - 58, "histoires testées")
    draw_arrow(c, MARGIN + 255, funnel_top - 58, PAGE_W - MARGIN - 104, funnel_top - 58, CORAL, 3)
    c.setFillColor(CORAL)
    c.setFont("Georgia-Bold", 25)
    c.drawRightString(PAGE_W - MARGIN - 18, funnel_top - 64, "6")
    c.setFont("Arial", 9.5)
    c.drawRightString(PAGE_W - MARGIN - 18, funnel_top - 80, "gagnantes retrouvées")
    y3 = funnel_top - 120
    rounded_box(c, MARGIN, y3 - 152, PAGE_W - 2 * MARGIN, 152, CORAL_SOFT, radius=15)
    c.setFillColor(CORAL)
    c.setFont("Georgia-Bold", 17)
    c.drawString(MARGIN + 18, y3 - 30, "Une reproduction réussie, mais pas parfaite")
    draw_para(
        c,
        "L'étude d'origine annonçait <b>16 gagnantes</b>. Notre première implémentation en trouve <b>6</b>. Une seconde implémentation, écrite séparément, retrouve exactement les mêmes six graines. Les deux façons de traiter le décalage vers le rouge gardent aussi les mêmes six.",
        MARGIN + 18,
        y3 - 51,
        PAGE_W - 2 * MARGIN - 36,
        BODY,
    )
    draw_para(
        c,
        "<b>Ce qui est reproduit :</b> l'existence d'une petite queue de cas favorables. <b>Ce qui reste non résolu :</b> pourquoi 6 ici contre 16 dans l'article source.",
        MARGIN + 18,
        y3 - 112,
        PAGE_W - 2 * MARGIN - 36,
        CARD,
    )


def page_supernova(c: canvas.Canvas) -> None:
    new_page(c, 4)
    y = title(
        c,
        "3. Le premier test",
        "Pourquoi les supernovae\npeuvent être indulgentes",
        "Une supernova de type Ia sert de chandelle standardisable : après correction, sa luminosité apparente permet d'estimer sa distance.",
    )
    diagram_y = y - 110
    c.setStrokeColor(GRID)
    c.setLineWidth(2)
    c.line(MARGIN + 20, diagram_y, PAGE_W - MARGIN - 20, diagram_y)
    c.setFillColor(GOLD)
    c.circle(MARGIN + 42, diagram_y, 15, fill=1, stroke=0)
    c.setStrokeColor(GOLD)
    for angle in range(0, 360, 45):
        a = math.radians(angle)
        c.line(MARGIN + 42 + 20 * math.cos(a), diagram_y + 20 * math.sin(a), MARGIN + 42 + 27 * math.cos(a), diagram_y + 27 * math.sin(a))
    c.setFillColor(BLUE)
    c.circle(PAGE_W - MARGIN - 46, diagram_y, 12, fill=1, stroke=0)
    c.setFillColor(INK)
    c.setFont("Arial-Bold", 9)
    c.drawString(MARGIN + 14, diagram_y - 42, "Supernova")
    c.drawRightString(PAGE_W - MARGIN - 16, diagram_y - 42, "Télescope")
    draw_arrow(c, MARGIN + 78, diagram_y + 18, PAGE_W - MARGIN - 78, diagram_y + 18, BLUE, 2)
    c.setFillColor(MUTED)
    c.setFont("Arial", 8.5)
    c.drawCentredString(PAGE_W / 2, diagram_y + 28, "la lumière additionne toute l'histoire du trajet")
    y2 = diagram_y - 74
    rounded_box(c, MARGIN, y2 - 118, PAGE_W - 2 * MARGIN, 118, GREEN_SOFT, radius=15)
    c.setFillColor(GREEN)
    c.setFont("Georgia-Bold", 17)
    c.drawString(MARGIN + 18, y2 - 29, "L'idée clé : une distance est un effet cumulé")
    draw_para(
        c,
        "La distance lumineuse dépend d'une somme continue de <b>1 / H</b> au cours du voyage, où H mesure la vitesse d'expansion. Si Λ pousse un peu trop à un moment puis pas assez plus tard, les écarts peuvent partiellement se compenser.",
        MARGIN + 18,
        y2 - 49,
        PAGE_W - 2 * MARGIN - 36,
        BODY,
    )
    y3 = y2 - 148
    c.setFillColor(INK)
    c.setFont("Georgia-Bold", 18)
    c.drawString(MARGIN, y3, "Une analogie : le trajet moyen")
    left = MARGIN
    right = PAGE_W - MARGIN
    baseline = y3 - 74
    c.setStrokeColor(MUTED)
    c.setDash(3, 3)
    c.line(left, baseline, right, baseline)
    c.setDash()
    pts = []
    for i in range(120):
        x = left + i * (right - left) / 119
        yy = baseline + 22 * math.sin(i * 0.18) + 7 * math.sin(i * 0.49)
        pts.append((x, yy))
    path = c.beginPath()
    path.moveTo(*pts[0])
    for pt in pts[1:]:
        path.lineTo(*pt)
    c.setStrokeColor(CORAL)
    c.setLineWidth(2.6)
    c.drawPath(path, stroke=1, fill=0)
    c.setFillColor(MUTED)
    c.setFont("Arial", 8.3)
    c.drawString(left, baseline - 25, "écarts positifs")
    c.drawRightString(right, baseline - 25, "et négatifs peuvent se compenser")
    y4 = y3 - 136
    rounded_box(c, MARGIN, y4 - 90, PAGE_W - 2 * MARGIN, 90, WHITE, stroke=GRID)
    draw_para(
        c,
        "Les six gagnantes améliorent légèrement le score supernova : leur Delta chi² va de <b>-0,53 à -3,85</b>. Ici, un score plus bas est meilleur. Le gain existe, mais il reste petit.",
        MARGIN + 18,
        y4 - 22,
        PAGE_W - 2 * MARGIN - 36,
        BODY,
    )


def page_bao(c: canvas.Canvas) -> None:
    new_page(c, 5)
    y = title(
        c,
        "4. Le second test",
        "BAO : une règle gravée\ndans l'Univers jeune",
        "Les oscillations acoustiques baryoniques, ou BAO, fournissent une longueur de référence héritée du plasma primordial.",
    )
    center_x = PAGE_W / 2
    center_y = y - 105
    for radius, alpha in [(78, 0.18), (55, 0.28), (32, 0.42)]:
        c.setStrokeColor(Color(BLUE.red, BLUE.green, BLUE.blue, alpha=alpha))
        c.setLineWidth(7)
        c.circle(center_x, center_y, radius, fill=0, stroke=1)
    c.setFillColor(GOLD)
    c.circle(center_x, center_y, 8, fill=1, stroke=0)
    c.setFillColor(MUTED)
    c.setFont("Arial", 8.5)
    c.drawCentredString(center_x, center_y - 98, "L'onde sonore laisse une échelle caractéristique : r_d")
    y2 = center_y - 128
    rounded_box(c, MARGIN, y2 - 86, PAGE_W - 2 * MARGIN, 86, BLUE_SOFT, radius=15)
    draw_para(
        c,
        "Contrairement à la supernova, BAO ne regarde pas seulement une distance. Elle compare les distances à une <b>règle standard</b>. Si la règle calculée est fausse, plusieurs mesures se décalent ensemble.",
        MARGIN + 18,
        y2 - 22,
        PAGE_W - 2 * MARGIN - 36,
        BODY,
    )
    y3 = y2 - 119
    c.setFillColor(INK)
    c.setFont("Georgia-Bold", 18)
    c.drawString(MARGIN, y3, "La règle attendue et les six règles calculées")
    ref_x = MARGIN + 18
    max_w = PAGE_W - 2 * MARGIN - 36
    scale = max_w / 145.5
    ref_y = y3 - 45
    c.setStrokeColor(BLUE)
    c.setLineWidth(10)
    c.line(ref_x, ref_y, ref_x + 145.5 * scale, ref_y)
    c.setFillColor(BLUE)
    c.setFont("Arial-Bold", 9)
    c.drawString(ref_x, ref_y + 12, "Référence : 145,5 Mpc")
    values = [123.5, 120.4, 116.5, 111.3, 104.5, 89.8]
    for i, val in enumerate(values):
        yy = ref_y - 30 - i * 17
        c.setStrokeColor(CORAL)
        c.setLineWidth(5)
        c.line(ref_x, yy, ref_x + val * scale, yy)
        c.setFillColor(INK)
        c.setFont("Arial", 7.6)
        c.drawString(ref_x + val * scale + 8, yy - 3, f"{str(val).replace('.', ',')} Mpc")
    rounded_box(c, MARGIN, 48, PAGE_W - 2 * MARGIN, 62, CORAL_SOFT, radius=14)
    draw_para(
        c,
        "Les six règles sont <b>15 % à 38 % trop courtes</b>. Or DESI mesure des rapports impliquant cette règle avec une précision de l'ordre du pourcent. L'écart est donc difficile à cacher.",
        MARGIN + 18,
        96,
        PAGE_W - 2 * MARGIN - 36,
        CARD,
    )


WINNERS = [
    ("52987", -3.85, 759, 123.5),
    ("57684", -2.93, 482, 116.5),
    ("5009", -1.74, 128, 120.4),
    ("87017", -1.61, 246, 111.3),
    ("36050", -1.08, 1974, 89.8),
    ("72489", -0.53, 1070, 104.5),
]


def page_results(c: canvas.Canvas) -> None:
    new_page(c, 6)
    y = title(
        c,
        "5. Le verdict",
        "Un petit gain, puis\nune très grosse pénalité",
        "Le Delta chi² mesure ici l'écart au modèle de référence. Négatif : meilleur. Positif : moins bon.",
    )
    x0 = MARGIN
    widths = [68, 100, 118, 96]
    headers = ["Graine", "Supernovae", "Test combiné", "r_d"]
    row_h = 44
    top = y - 8
    c.setFillColor(INK)
    c.roundRect(x0, top - 31, sum(widths), 31, 10, fill=1, stroke=0)
    xx = x0
    for header, w in zip(headers, widths):
        c.setFillColor(WHITE)
        c.setFont("Arial-Bold", 8.2)
        c.drawString(xx + 10, top - 20, header)
        xx += w
    for i, (seed, sn, joint, rd) in enumerate(WINNERS):
        yy = top - 31 - (i + 1) * row_h
        fill = WHITE if i % 2 == 0 else HexColor("#F0EBE2")
        rounded_box(c, x0, yy, sum(widths), row_h - 3, fill, radius=6)
        xx = x0
        c.setFillColor(INK)
        c.setFont("Arial-Bold", 9.6)
        c.drawString(xx + 10, yy + 16, seed)
        xx += widths[0]
        rounded_box(c, xx + 8, yy + 10, 66, 22, GREEN_SOFT, radius=11)
        c.setFillColor(GREEN)
        c.setFont("Arial-Bold", 9)
        c.drawCentredString(xx + 41, yy + 17, f"{sn:.2f}".replace(".", ","))
        xx += widths[1]
        severity = min(1, math.log10(joint) / math.log10(2000))
        bar_w = 64 + 28 * severity
        rounded_box(c, xx + 8, yy + 10, bar_w, 22, CORAL_SOFT, radius=11)
        c.setFillColor(CORAL)
        c.setFont("Arial-Bold", 9)
        c.drawString(xx + 18, yy + 17, f"+{joint}")
        xx += widths[2]
        c.setFillColor(INK)
        c.setFont("Arial", 9)
        c.drawString(xx + 10, yy + 17, f"{str(rd).replace('.', ',')} Mpc")
    note_x = x0 + sum(widths) + 16
    note_w = PAGE_W - MARGIN - note_x
    rounded_box(c, note_x, top - 295, note_w, 295, BLUE_SOFT, radius=14)
    c.setFillColor(BLUE)
    c.setFont("Georgia-Bold", 16)
    c.drawString(note_x + 14, top - 30, "Comment lire")
    draw_para(
        c,
        "Le meilleur gain sur les supernovae est <b>-3,85</b>.",
        note_x + 14,
        top - 52,
        note_w - 28,
        CARD,
    )
    draw_para(
        c,
        "La plus petite pénalité du test combiné est <b>+128</b>.",
        note_x + 14,
        top - 112,
        note_w - 28,
        CARD,
    )
    draw_para(
        c,
        "Le second test ne fait donc pas qu'annuler le petit avantage. Il le dépasse largement.",
        note_x + 14,
        top - 175,
        note_w - 28,
        CARD,
    )
    y2 = top - 334
    rounded_box(c, MARGIN, y2 - 110, PAGE_W - 2 * MARGIN, 110, GOLD_SOFT, radius=15)
    c.setFillColor(INK)
    c.setFont("Georgia-Bold", 17)
    c.drawString(MARGIN + 18, y2 - 28, "Nous avons aussi avantagé les six univers")
    draw_para(
        c,
        "On a autorisé leur règle r_d à se déplacer dans une enveloppe volontairement favorable, puis on a réajusté les paramètres. La plus petite pénalité restante est proche de <b>+83</b>, au-dessus du seuil fixé à +30 avant le test.",
        MARGIN + 18,
        y2 - 48,
        PAGE_W - 2 * MARGIN - 36,
        BODY,
    )
    c.setFillColor(MUTED)
    c.setFont("Arial", 7.8)
    c.drawString(MARGIN, 54, "Attention : cette enveloppe est un stress test heuristique, pas une borne physique exacte.")


def page_limits(c: canvas.Canvas) -> None:
    new_page(c, 7)
    y = title(
        c,
        "6. La bonne conclusion",
        "Ce que nous avons montré.\nEt ce que nous n'avons pas montré.",
        "En science, une conclusion forte doit avoir des frontières nettes.",
    )
    col_w = (PAGE_W - 2 * MARGIN - 16) / 2
    left_x = MARGIN
    right_x = MARGIN + col_w + 16
    box_y = y - 257
    rounded_box(c, left_x, box_y, col_w, 257, GREEN_SOFT, radius=15)
    rounded_box(c, right_x, box_y, col_w, 257, CORAL_SOFT, radius=15)
    c.setFillColor(GREEN)
    c.setFont("Georgia-Bold", 17)
    c.drawString(left_x + 16, y - 30, "Oui, le résultat dit")
    shown = [
        "Deux codes séparés retrouvent les mêmes six gagnantes.",
        "Les mêmes six survivent aux deux traitements du décalage vers le rouge.",
        "Sous la calibration déclarée, les six échouent au test combiné avec BAO.",
        "Un stress test favorable laisse encore une grande marge.",
    ]
    yy = y - 58
    for item in shown:
        c.setFillColor(GREEN)
        c.circle(left_x + 20, yy - 5, 4, fill=1, stroke=0)
        yy = draw_para(c, item, left_x + 32, yy, col_w - 48, CARD) - 14
    c.setFillColor(CORAL)
    c.setFont("Georgia-Bold", 17)
    c.drawString(right_x + 16, y - 30, "Non, le résultat ne dit pas")
    not_shown = [
        "Que toutes les histoires Everpresent Λ possibles échouent.",
        "Que le modèle entier est définitivement réfuté.",
        "Que le calcul remplace une recombinaison complète.",
        "Que l'écart entre 6 et 16 gagnantes est expliqué.",
    ]
    yy = y - 58
    for item in not_shown:
        c.setFillColor(CORAL)
        c.setLineWidth(2)
        c.line(right_x + 16, yy - 9, right_x + 24, yy - 1)
        c.line(right_x + 24, yy - 9, right_x + 16, yy - 1)
        yy = draw_para(c, item, right_x + 32, yy, col_w - 48, CARD) - 14
    y2 = box_y - 31
    rounded_box(c, MARGIN, y2 - 128, PAGE_W - 2 * MARGIN, 128, BLUE_SOFT, radius=15)
    c.setFillColor(BLUE)
    c.setFont("Georgia-Bold", 17)
    c.drawString(MARGIN + 18, y2 - 30, "La principale question encore ouverte")
    draw_para(
        c,
        "Il faudrait calculer de manière entièrement cohérente la <b>recombinaison</b> et les <b>perturbations cosmologiques</b> dans un Univers où Λ fluctue. Cela vérifierait si la position réelle du pic BAO peut différer du calcul de fond utilisé ici.",
        MARGIN + 18,
        y2 - 51,
        PAGE_W - 2 * MARGIN - 36,
        BODY,
    )
    y3 = y2 - 156
    c.setFillColor(INK)
    c.setFont("Georgia-Bold", 22)
    c.drawCentredString(PAGE_W / 2, y3, "Une exclusion conditionnelle solide")
    c.setFillColor(MUTED)
    c.setFont("Arial", 9.5)
    c.drawCentredString(PAGE_W / 2, y3 - 23, "n'est pas un théorème universel, et c'est déjà un vrai résultat scientifique.")


def page_takeaways(c: canvas.Canvas) -> None:
    new_page(c, 8)
    y = title(c, "7. À retenir", "Si vous ne retenez\nque trois choses", None)
    cards = [
        ("1", "Le hasard peut produire de rares bons cas", "Parmi 90 000 histoires, six imitent un peu mieux les supernovae que le modèle de référence."),
        ("2", "Une autre mesure peut casser l'illusion", "Les supernovae cumulent l'expansion. BAO ajoute une règle héritée de l'Univers jeune."),
        ("3", "Les limites font partie du résultat", "Les six cas échouent fortement, mais cela ne réfute pas toutes les formes possibles d'Everpresent Λ."),
    ]
    yy = y
    for num, head, body in cards:
        rounded_box(c, MARGIN, yy - 102, PAGE_W - 2 * MARGIN, 88, WHITE, stroke=GRID)
        c.setFillColor([CORAL, BLUE, GREEN][int(num) - 1])
        c.circle(MARGIN + 31, yy - 58, 18, fill=1, stroke=0)
        c.setFillColor(WHITE)
        c.setFont("Georgia-Bold", 16)
        c.drawCentredString(MARGIN + 31, yy - 64, num)
        c.setFillColor(INK)
        c.setFont("Arial-Bold", 11)
        c.drawString(MARGIN + 62, yy - 42, head)
        draw_para(c, body, MARGIN + 62, yy - 54, PAGE_W - 2 * MARGIN - 80, CARD)
        yy -= 104
    vocab_y = yy - 28
    c.setFillColor(INK)
    c.setFont("Georgia-Bold", 17)
    c.drawString(MARGIN, vocab_y, "Mini-vocabulaire")
    vocab = [
        ("Λ", "énergie noire dans les équations cosmologiques"),
        ("H", "vitesse d'expansion de l'Univers"),
        ("r_d", "longueur de la règle acoustique primordiale"),
        ("Delta chi²", "différence de score par rapport à une référence"),
    ]
    vy = vocab_y - 24
    for i, (term, definition) in enumerate(vocab):
        x = MARGIN + (i % 2) * ((PAGE_W - 2 * MARGIN) / 2)
        row_y = vy - (i // 2) * 40
        c.setFillColor(BLUE)
        c.setFont("Arial-Bold", 9.5)
        c.drawString(x, row_y, term)
        c.setFillColor(MUTED)
        c.setFont("Arial", 8.2)
        c.drawString(x + 54, row_y, definition)
    source_y = vy - 106
    rounded_box(c, MARGIN, 61, PAGE_W - 2 * MARGIN, source_y - 61, BLUE_SOFT, radius=14)
    c.setFillColor(BLUE)
    c.setFont("Georgia-Bold", 15)
    c.drawString(MARGIN + 16, source_y - 25, "Pour aller plus loin")
    draw_para(
        c,
        "Preprint et archive reproductible : <link href='https://doi.org/10.5281/zenodo.21721755' color='#376FA6'>doi.org/10.5281/zenodo.21721755</link><br/>Code public : <link href='https://github.com/romainsimon/everpresent-lambda-adjudication' color='#376FA6'>github.com/romainsimon/everpresent-lambda-adjudication</link>",
        MARGIN + 16,
        source_y - 43,
        PAGE_W - 2 * MARGIN - 32,
        SMALL,
    )
    draw_para(
        c,
        "<b>Outils et ressources :</b> Claude et Codex ont aidé à la recherche bibliographique, au code, aux vérifications contradictoires et à la rédaction. ReportLab a produit ce PDF. L'illustration de couverture a été générée par un modèle d'image OpenAI. Les valeurs numériques viennent des artefacts publics du preprint. Ce document et le preprint n'ont pas encore été évalués par les pairs.",
        MARGIN + 16,
        source_y - 86,
        PAGE_W - 2 * MARGIN - 32,
        ParagraphStyle("disclosure", parent=SMALL, fontSize=7.2, leading=9.5),
    )


def build() -> None:
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    c = canvas.Canvas(str(OUTPUT), pagesize=A4, pageCompression=1)
    c.setTitle("Six univers prometteurs face à une règle cosmique")
    c.setAuthor("Romain Simon")
    c.setSubject("Guide grand public en français sur le test Everpresent Lambda")
    for page_fn in (
        page_cover,
        page_lambda,
        page_method,
        page_supernova,
        page_bao,
        page_results,
        page_limits,
        page_takeaways,
    ):
        page_fn(c)
        c.showPage()
    c.save()
    print(OUTPUT)


if __name__ == "__main__":
    build()
