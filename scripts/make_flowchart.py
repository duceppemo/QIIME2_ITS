"""Draws the pipeline flowchart shown on the wiki's Home page. Standard library only.

Usage: python3 scripts/make_flowchart.py docs/pipeline_flowchart.svg

Edit the stages below and run it again when the pipeline's steps change.
"""
import sys
from xml.sax.saxutils import escape

W = 1000
MARGIN = 30
PAD = 24                      # band padding, left/right
BAND_W = W - 2 * MARGIN
INNER_X = MARGIN + PAD
INNER_W = BAND_W - 2 * PAD
HEADER = 50                   # band header height
CARD_H = 62
GAP = 24
BAND_GAP = 38                 # room for the arrow between two bands

INK = '#14233b'
MUTED = '#5b6677'
LINE = '#8a97a8'
SANS = "'Segoe UI', -apple-system, 'Helvetica Neue', Helvetica, Arial, sans-serif"
MONO = "ui-monospace, 'SF Mono', Menlo, Consolas, 'DejaVu Sans Mono', monospace"

# name: (accent, tint) -- the accents are the logo's colours.
STAGES = {
    'inputs': ('#0d2c5a', '#eef2f8'),
    'prep': ('#1f73c4', '#eaf3fc'),
    'core': ('#0f8a6e', '#e7f5f0'),
    'stats': ('#d97a0d', '#fdf3e6'),
    'outputs': ('#4a3f9f', '#efedf9'),
}

out = []


def text(x, y, content, size, fill, weight='400', anchor='middle', family=SANS, spacing=None):
    extra = f' letter-spacing="{spacing}"' if spacing else ''
    out.append(f'<text x="{x:g}" y="{y:g}" font-family="{family}" font-size="{size}" font-weight="{weight}" '
               f'fill="{fill}" text-anchor="{anchor}"{extra}>{escape(content)}</text>')


def band(y, height, stage, number, title, note=None):
    accent, tint = STAGES[stage]
    out.append(f'<rect x="{MARGIN}" y="{y}" width="{BAND_W}" height="{height}" rx="16" fill="{tint}"/>')
    out.append(f'<circle cx="{INNER_X + 13}" cy="{y + 26}" r="13" fill="{accent}"/>')
    text(INNER_X + 13, y + 31, str(number), 14, '#ffffff', '700')
    text(INNER_X + 38, y + 31, title.upper(), 13, accent, '700', anchor='start', spacing='1.2')
    if note:
        text(MARGIN + BAND_W - PAD, y + 31, note, 12.5, MUTED, anchor='end')


def card(x, y, width, stage, title, subtitle=None, mono=False, dashed=False):
    accent, _ = STAGES[stage]
    dash = ' stroke-dasharray="6 4"' if dashed else ''
    out.append(f'<rect x="{x:g}" y="{y:g}" width="{width:g}" height="{CARD_H}" rx="10" fill="#ffffff" '
               f'stroke="{accent}" stroke-width="1.6"{dash}/>')
    center = x + width / 2
    if subtitle:
        text(center, y + 27, title, 14.5, INK, '600')
        text(center, y + 46, subtitle, 11.5 if mono else 12.5, MUTED, family=MONO if mono else SANS)
    else:
        text(center, y + 36, title, 14.5, INK, '600')


def columns(count, gap=GAP):
    width = (INNER_W - gap * (count - 1)) / count
    return [INNER_X + index * (width + gap) for index in range(count)], width


def path(d, arrow=True):
    marker = ' marker-end="url(#arrow)"' if arrow else ''
    out.append(f'<path d="{d}" fill="none" stroke="{LINE}" stroke-width="1.6" stroke-linecap="round" '
               f'stroke-linejoin="round"{marker}/>')


def down(x, y1, y2):
    path(f'M{x:g} {y1:g} V{y2 - 2:g}')


def elbow(x1, y1, x2, y2):
    """Down from (x1, y1), across, and down to (x2, y2), with rounded corners."""
    middle = (y1 + y2) / 2
    radius = 8
    side = 1 if x2 > x1 else -1
    path(f'M{x1:g} {y1:g} V{middle - radius:g} Q{x1:g} {middle:g} {x1 + side * radius:g} {middle:g} '
         f'H{x2 - side * radius:g} Q{x2:g} {middle:g} {x2:g} {middle + radius:g} V{y2 - 2:g}')


def between_bands(y):
    down(W / 2, y + 7, y + BAND_GAP - 6)


y = MARGIN

# 1. Inputs
height = HEADER + CARD_H + PAD
band(y, height, 'inputs', 1, 'Your inputs')
xs, width = columns(3)
for x, (title, subtitle) in zip(xs, [('FASTQ reads', 'single-end or paired-end'),
                                    ('Metadata file', 'what each sample is'),
                                    ('Classifier', 'UNITE, NCBI or your own sequences')]):
    card(x, y + HEADER, width, 'inputs', title, subtitle)
y += height
between_bands(y)
y += BAND_GAP

# 2. Read preparation
height = HEADER + CARD_H + PAD
band(y, height, 'prep', 2, 'Read preparation', 'optional: each step runs only when its flag is given')
xs, width = columns(3, gap=40)
for x, (title, subtitle) in zip(xs, [('Reverse complement', '-rc'),
                                    ('Extract ITS1 or ITS2 · ITSxpress', '--extract-its1 / --extract-its2'),
                                    ('Filter reads by length · BBDuk', '--min-len / --max-len')]):
    card(x, y + HEADER, width, 'prep', title, subtitle, mono=True, dashed=True)
for x in xs[:-1]:
    path(f'M{x + width + 8:g} {y + HEADER + CARD_H / 2:g} H{x + width + 40 - 9:g}')
y += height
between_bands(y)
y += BAND_GAP

# 3. Core analysis
ROW_GAP = 40
height = HEADER + 3 * CARD_H + 2 * ROW_GAP + PAD
band(y, height, 'core', 3, 'Core analysis')
xs, width = columns(4)
row1, row2, row3 = (y + HEADER + index * (CARD_H + ROW_GAP) for index in range(3))
wide = 300
left = (xs[0] + xs[1] + width) / 2    # centre of the first two columns
right = (xs[2] + xs[3] + width) / 2   # centre of the last two
card(W / 2 - wide / 2, row1, wide, 'core', 'Denoise reads into ASVs', 'DADA2')
card(left - wide / 2, row2, wide, 'core', 'Build the phylogenetic tree', 'MAFFT + FastTree')
card(right - wide / 2, row2, wide, 'core', 'Assign taxonomy to each ASV', 'with your classifier')
for x, (title, subtitle) in zip(xs, [('Alpha & beta diversity', 'rarefied to a common depth'),
                                    ('Rarefaction curves', 'sequencing depth check'),
                                    ('Composition bar plot', 'who is in each sample'),
                                    ('ASV table + taxonomy', 'BIOM format')]):
    card(x, row3, width, 'core', title, subtitle)
for target in (left, right):
    elbow(W / 2, row1 + CARD_H, target, row2)
for parent, children in ((left, xs[:2]), (right, xs[2:])):
    for x in children:
        elbow(parent, row2 + CARD_H, x + width / 2, row3)
y += height
between_bands(y)
y += BAND_GAP

# 4. Advanced statistics
height = HEADER + CARD_H + PAD
band(y, height, 'stats', 4, 'Advanced statistics', 'on by default; skip with --skip-advanced-stats')
xs, width = columns(4)
for x, (title, subtitle) in zip(xs, [('Alpha diversity by group', 'Kruskal-Wallis test'),
                                    ('Beta diversity by group', 'PERMANOVA'),
                                    ('Genus-level composition', 'relative abundance'),
                                    ('Sample classifiers', 'random forest')]):
    card(x, y + HEADER, width, 'stats', title, subtitle)
y += height
between_bands(y)
y += BAND_GAP

# 5. Outputs
height = HEADER + CARD_H + PAD
band(y, height, 'outputs', 5, 'What you get', 'the report is on by default; skip with --skip-report')
xs, width = columns(4)
for x, (title, subtitle) in zip(xs, [('PDF report', 'report.pdf'),
                                    ('Result tables', 'report_tables/*.tsv'),
                                    ('QIIME2 artifacts', '.qza and .qzv files'),
                                    ('Logs and provenance', 'logs/, run_metadata.json')]):
    card(x, y + HEADER, width, 'outputs', title, subtitle, mono=True)
y += height

H = y + MARGIN
svg = [
    f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H:g}" width="{W}" height="{H:g}" role="img" '
    f'aria-labelledby="title desc">',
    '<title id="title">What qiime2-its does, from fastq files to the PDF report</title>',
    '<desc id="desc">Five stages. 1, your inputs: fastq reads, a metadata file and a classifier. 2, optional read '
    'preparation: reverse complement, ITS1 or ITS2 extraction with ITSxpress, read-length filtering with BBDuk. '
    '3, core analysis: DADA2 denoises the reads into ASVs; a phylogenetic tree leads to alpha and beta diversity '
    'and rarefaction curves; taxonomy leads to a composition bar plot and an ASV table with taxonomy. '
    '4, advanced statistics: Kruskal-Wallis, PERMANOVA, genus-level composition, sample classifiers. '
    '5, outputs: a PDF report, result tables, QIIME2 artifacts, logs and provenance.</desc>',
    '<defs><marker id="arrow" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="7" markerHeight="7" '
    f'orient="auto-start-reverse"><path d="M1 1 L9 5 L1 9 Z" fill="{LINE}"/></marker></defs>',
    f'<rect x="0.5" y="0.5" width="{W - 1}" height="{H - 1:g}" rx="20" fill="#ffffff" stroke="#d5dbe3"/>',
    *out,
    '</svg>',
]
with open(sys.argv[1], 'w', encoding='utf-8') as handle:
    handle.write('\n'.join(svg) + '\n')
print(f'{sys.argv[1]}: {W} x {H:g}')
