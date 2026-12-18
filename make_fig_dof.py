#!/usr/bin/env python3
"""simulant — 분석자 자유도 다중우주 도판.

왜 필요한가. 제목과 초록이 '분석자 자유도에 걸친 감사' 라고 말하는데, 본문
도판은 한 장이고 그 장은 패널 구성과 공간만 보여 준다. 자유도 자체를 보여
주는 그림이 없다. 여기서는 outputs/shape_reduction.json 한 파일이 같은
실행으로 낸 2(중복좌표 규칙) x 3(풀·지정집합) x 3(공간) x 6(통계량) =
108 개 사양의 정확검정 p 를 전부 그린다. 추정값은 하나도 넣지 않는다.

한 파일에서만 읽는 이유. permutation_statistics.json 과 rollback_c.json 도
같은 구성을 담지만 좌표 축소 규칙이 서로 달라 직접 비교가 되지 않는다.
비교 가능한 축을 한 실행 안에서만 세운다.
"""
import json

import fig_annot
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator

FS_LABEL, FS_AXIS, FS_TICK, FS_LEG, FS_ANNOT = 19, 15, 14, 12, 12
C_INK = '#333333'
C_REF = '#B84040'
C_POOL = {'panel28_incumbent3': '#4AACB0',
          'panel35_incumbent3': '#C94F4A',
          'panel35_incumbent_plus_lit8': '#5B8DB8'}
MK_RULE = {'full': 'o', 'reduced': '^'}
plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 15,
                     'axes.labelsize': FS_AXIS, 'xtick.labelsize': FS_TICK,
                     'ytick.labelsize': FS_TICK, 'legend.fontsize': FS_LEG,
                     'axes.facecolor': 'white', 'figure.facecolor': 'white'})

CFG_LBL = {'panel28_incumbent3': 'twenty-eight-compound pool',
           'panel35_incumbent3': 'thirty-five-compound pool',
           'panel35_incumbent_plus_lit8':
               'thirty-five, literature five designated'}
SPACE_LBL = {'structural': 'structural / physicochemical',
             'electronic3': 'GFN2 electronic',
             'merged': 'merged'}
STAT_LBL = {'mean_diff': 'mean difference',
            'median_diff': 'median difference',
            'mean_logratio': 'mean log ratio',
            'mean_dsim': 'mean simulant distance',
            'n_closer': 'count of nearer interferents',
            'n_valid': 'count of valid matches'}
RULE_LBL = {'full': 'nine shape coordinates kept',
            'reduced': 'three inertial primitives only'}
SPACES = ('structural', 'electronic3', 'merged')
STATS = ('mean_diff', 'median_diff', 'mean_logratio', 'mean_dsim',
         'n_closer', 'n_valid')
ALPHA = 0.05


def panel_label(ax, L, dy=6):
    ax.annotate(f'({L})', xy=(0.0, 1.0), xycoords='axes fraction',
                xytext=(0, dy), textcoords='offset points',
                fontsize=FS_LABEL, fontweight='bold', va='bottom',
                ha='left', annotation_clip=False)


V = json.load(open('outputs/shape_reduction.json'))['variants']
rows = []
for rule in ('full', 'reduced'):
    for cfg in CFG_LBL:
        for sp in SPACES:
            st = V[rule][cfg][sp]['statistics']
            for s in STATS:
                rows.append({'rule': rule, 'cfg': cfg, 'space': sp,
                             'stat': s, 'p': float(st[s]['p'])})
rows.sort(key=lambda r: r['p'])
n = len(rows)
x = list(range(1, n + 1))

n_sig = sum(1 for r in rows if r['p'] < ALPHA)
n_sig28 = sum(1 for r in rows if r['p'] < ALPHA
              and r['cfg'] == 'panel28_incumbent3')
n_sig_red = sum(1 for r in rows if r['p'] < ALPHA and r['rule'] == 'reduced')
n_sig_full = n_sig - n_sig_red
p_min = min(r['p'] for r in rows)

fig = plt.figure(figsize=(10.0, 9.0))
gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.22], hspace=0.17,
                      left=0.335, right=0.985, top=0.965, bottom=0.075)
ax = fig.add_subplot(gs[0])
axm = fig.add_subplot(gs[1], sharex=ax)

# --- (a) 사양 곡선 -------------------------------------------------------
for cfg, col in C_POOL.items():
    for rule, mk in MK_RULE.items():
        xs = [x[i] for i, r in enumerate(rows)
              if r['cfg'] == cfg and r['rule'] == rule]
        ys = [r['p'] for r in rows if r['cfg'] == cfg and r['rule'] == rule]
        ax.scatter(xs, ys, s=46, marker=mk, facecolor=col,
                   edgecolor='white', linewidth=0.6, zorder=3)
ax.axhline(ALPHA, color=C_REF, ls='--', lw=1.6, dashes=(5, 3), zorder=2)
ax.set_yscale('log')
# R-15. 데이터 위에 빈 띠를 만들고 범례와 주석을 전부 거기에 넣는다.
ax.set_ylim(0.0155, 4.2)
ax.set_yticks([0.02, 0.05, 0.1, 0.2, 0.5, 1.0])
ax.set_yticklabels(['0.02', '0.05', '0.1', '0.2', '0.5', '1.0'])
ax.yaxis.set_minor_locator(NullLocator())
ax.spines['left'].set_bounds(0.02, 1.0)
ax.spines[['top', 'right']].set_visible(False)
ax.grid(color='#DDDDDD', ls='--', lw=0.6, axis='y')
ax.set_axisbelow(True)
ax.set_ylabel('exact one-sided $p$')
ax.yaxis.set_label_coords(-0.085, 0.42)
ax.tick_params(labelbottom=False)
ax.set_xlim(0, n + 1)

# 주석은 곡선 아래 빈 영역에 둔다. 상단 띠는 범례 전용이다.
ax.text(26, 0.0305, f'{n_sig} of {n} specifications fall below 0.05.',
        fontsize=FS_ANNOT, color=C_INK, va='center', ha='left')
ax.text(26, 0.0205, f'None falls below 0.01; the smallest is {p_min:.3f}.',
        fontsize=FS_ANNOT, color=C_INK, va='center', ha='left')
handles = [Line2D([], [], ls='', marker='o', ms=8, mfc=c, mec='white',
                  label=CFG_LBL[k]) for k, c in C_POOL.items()]
handles += [Line2D([], [], ls='', marker=MK_RULE[k], ms=8, mfc='#888888',
                   mec='white', label=RULE_LBL[k]) for k in MK_RULE]
ax.legend(handles=handles, loc='upper right', frameon=False, ncol=2,
          handletextpad=0.4, labelspacing=0.30, columnspacing=1.4,
          borderpad=0.0, bbox_to_anchor=(1.0, 1.02))
panel_label(ax, 'a')

# --- (b) 선택 행렬 -------------------------------------------------------
groups = [('pool and designated set',
           [(k, CFG_LBL[k]) for k in CFG_LBL], 'cfg'),
          ('descriptor space',
           [(k, SPACE_LBL[k]) for k in SPACES], 'space'),
          ('test statistic',
           [(k, STAT_LBL[k]) for k in STATS], 'stat'),
          ('redundant-coordinate rule',
           [(k, RULE_LBL[k]) for k in MK_RULE], 'rule')]
# 그룹 이름은 자기 행을 따로 쓴다. 행 라벨 위에 겹쳐 쓰지 않는다.
ylab, ypos, ygrp, heads, yy = [], [], [], [], 0.0
for gname, items, field in groups:
    heads.append((yy, gname))
    yy += 1.0
    for key, lbl in items:
        ylab.append(lbl)
        ypos.append(yy)
        ygrp.append((field, key))
        yy += 1.0
    yy += 0.7
for i, (field, key) in enumerate(ygrp):
    xs = [x[j] for j, r in enumerate(rows) if r[field] == key]
    col = C_POOL[key] if field == 'cfg' else '#555555'
    axm.scatter(xs, [ypos[i]] * len(xs), s=14, marker='|',
                color=col, linewidth=1.6)
axm.set_yticks(ypos)
axm.set_yticklabels(ylab, fontsize=FS_ANNOT)
axm.set_ylim(yy - 0.4, -0.9)
axm.set_xlim(0, n + 1)
axm.set_xlabel('specifications, ordered by exact $p$')
axm.spines[['top', 'right']].set_visible(False)
axm.tick_params(axis='y', length=0)
for ypx, gname in heads:
    axm.annotate(gname, xy=(0.0, ypx), xycoords=('axes fraction', 'data'),
                 xytext=(-6, 0), textcoords='offset points',
                 fontsize=FS_ANNOT, fontweight='bold', color=C_INK,
                 va='center', ha='right', annotation_clip=False)
axm.axvline(n_sig + 0.5, color=C_REF, ls='--', lw=1.6, dashes=(5, 3),
            zorder=1)
panel_label(axm, 'b')

fig_annot.record('Fig_dof', 'panel_a_count',
                 f'{n_sig} of {n} specifications fall below 0.05')
fig_annot.record('Fig_dof', 'panel_a_floor',
                 f'none falls below 0.01; the smallest is {p_min:.3f}')
fig_annot.record('Fig_dof', 'panel_b_pool',
                 f'{n_sig28} of the {n_sig} are on the twenty-eight-compound '
                 f'pool')
fig_annot.record('Fig_dof', 'panel_b_rule',
                 f'{n_sig_full} of the {n_sig} keep the nine shape '
                 f'coordinates, {n_sig_red} survive the reduction')
fig.savefig('outputs/Fig_dof.png', dpi=600, bbox_inches='tight',
            facecolor='white')
print(f'[fig_dof] 사양 {n}개, p<0.05 {n_sig}개 (28종 풀 {n_sig28}개, '
      f'축소 규칙 {n_sig_red}개), 최소 p {p_min:.4f}')
