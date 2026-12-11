"""Final LDL cholesterol figure. Panel a uses HR, panels b and c use paired log-HR changes."""
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter
import pandas as pd
from PIL import Image
from ehj_final_bwas import figure5_data

INK = "#193745"
TEAL = "#08766D"
GREY = "#52656b"
PALE = "#b8c6c9"


def panel(fig, data, letter, title, rect, xlim, ticks, positions, xlabel):
    rows = data[data.panel.eq(letter)]
    ax = fig.add_axes(rect)
    ends = rows[["lower95","upper95","random_p025","random_p975"]]
    low, high = ends.min().min(), ends.max().max()
    # Keep the published scale unless new inputs require more space.
    pad = .04*(high-low)
    ax.set_xlim(min(xlim[0], low-pad), max(xlim[1], high+pad))
    ax.set_ylim(min(positions)-.5, max(positions)+.58)
    ax.axvline(1 if letter == "a" else 0, ls="--", lw=.9, color="#839399", zorder=0)
    for r, y in zip(rows.itertuples(), positions):
        color = "#995421" if letter=="b" and y<2 else TEAL
        if letter == "c":
            ax.plot([r.random_p025,r.random_p975], [y-.21]*2, color=PALE, lw=3, solid_capstyle="butt")
        ax.errorbar(r.estimate, y, xerr=[[r.estimate-r.lower95],[r.upper95-r.estimate]],
                    fmt="o", ms=4, color=color, lw=1.35, capsize=2, zorder=3)
        yfig = fig.transFigure.inverted().transform(ax.transData.transform((0,y)))[1]
        fig.text(.026, yfig, r.label, va="center", fontsize=8.4, color=INK)
        digits = 3 if letter=="a" else 4
        label = f"{r.estimate:.{digits}f} ({r.lower95:.{digits}f}–{r.upper95:.{digits}f})"
        fig.text(.734, yfig, label, fontsize=8.3, color=INK, va="center")
    ax.set_yticks([])
    ax.set_xticks(ticks)
    ax.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.tick_params(axis="x", labelsize=7.2, colors=GREY, length=2, pad=1)
    ax.spines[["top","left","right"]].set_visible(False)
    ax.spines["bottom"].set_color(PALE)
    ax.set_xlabel(xlabel, fontsize=8, labelpad=1.1, color=GREY)
    upper=rect[1]+rect[3]+.012
    fig.text(.002, upper, letter, fontfamily="DejaVu Sans", fontweight="bold", fontsize=13, color="black")
    fig.text(.029, upper, title, weight="bold", fontsize=10, color=INK)


def render(source, out):
    with pd.ExcelFile(source) as book:
        data = figure5_data(book.parse("bwas_priority"), book.parse("bwas_sensitivity"))
    data.to_csv(out/"Figure5_source.csv", index=False)
    with mpl.rc_context():
        mpl.rcdefaults()
        mpl.rcParams.update({"font.family":"DejaVu Sans", "font.size":8.7, "pdf.fonttype":42, "axes.unicode_minus":True})
        fig=plt.figure(figsize=(7.2,6.32),facecolor="white")
        panel(fig,data,"a","Routine LDL cholesterol and subsequent hospital CAD",[.422,.792,.288,.143],
              (.956,1.077),[.96,1,1.04,1.07],[2,1,0],"Hazard ratio per SD")
        panel(fig,data,"b","Change in the CAD association after excluding prior history",[.422,.467,.288,.220],
              (-.01,.09),[0,.04,.08],[4.2,3.2,2.2,.85,-.15],"Paired change in log hazard ratio")
        panel(fig,data,"c","Change in the LDL cholesterol association across six outcomes",[.422,.092,.288,.268],
              (-.014,.09),[0,.04,.08],list(range(5,-1,-1)),"Paired change in log hazard ratio")
        fig.savefig(out/"Figure5.pdf")
        fig.savefig(out/"Figure5.png",dpi=600)
        fig.savefig(out/"Figure5.jpg",dpi=600,facecolor="white",
                    pil_kwargs={"quality":98,"subsampling":0,"optimize":True})
        plt.close(fig)
    with Image.open(out/"Figure5.png") as im:
        im.convert("RGB").save(out/"Figure5.tif",dpi=(600,600),compression="tiff_lzw")
