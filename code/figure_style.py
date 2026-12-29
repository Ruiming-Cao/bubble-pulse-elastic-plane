"""Shared typography for 7-inch figures placed at the 384 TeX point text width."""
import matplotlib as mpl
from matplotlib import font_manager as fm
from matplotlib.text import Text
PT=9.0*7.0*72.27/384.0
def configure():
    # Prefer the typeface used for the release. Do not redistribute font files.
    candidates=['Times New Roman','Liberation Serif','STIXGeneral']
    family=next(font for font in candidates if any(f.name==font for f in fm.fontManager.ttflist))
    mpl.rcParams.update({
        'font.family':family,'font.size':PT,'axes.labelsize':PT,
        'axes.titlesize':PT,'xtick.labelsize':PT,'ytick.labelsize':PT,
        'mathtext.fontset':'custom','mathtext.rm':family,'mathtext.it':family+':italic',
        'mathtext.bf':family+':bold','mathtext.bfit':family+':italic:bold',
        'mathtext.cal':'STIXNonUnicode:italic','mathtext.fallback':'stix',
        'pdf.fonttype':42,'axes.linewidth':.8,'axes.spines.right':False,
        'axes.spines.top':False,'xtick.minor.width':.78,'ytick.minor.width':.78,
        'legend.fontsize':PT,'legend.title_fontsize':PT,'legend.frameon':False,
        'legend.borderaxespad':.26,'legend.labelspacing':.20,'legend.handlelength':1.55,
        'legend.handletextpad':.36,'legend.borderpad':.2,'legend.columnspacing':.6,
        'xtick.direction':'out','ytick.direction':'out','xtick.major.pad':2.5,
        'ytick.major.pad':2.5,'axes.labelpad':2.3,'axes.axisbelow':True,
        'text.hinting':'none','savefig.dpi':360,'lines.linewidth':1.65,
        'axes.prop_cycle':mpl.cycler(color=['#173b59','#00796b','#bf4e20','#7351a0'])})
def panel(ax,i):
    ax.text(-.10,1.012,'('+chr(97+i)+')',transform=ax.transAxes,
            ha='right',va='bottom',fontstyle='italic')
def save_figure(fig,base,stem):
    from matplotlib import pyplot as plt
    assert abs(fig.get_figwidth()-7.)<1.e-6
    fig.savefig(base/'figures'/(stem+'.pdf'),metadata={'CreationDate':None,'ModDate':None})
    # Base text must be uniform. Math sub/superscripts scale automatically.
    for t in fig.findobj(Text):
        if t.get_visible() and t.get_text():
            assert abs(t.get_fontsize()-PT)<1e-4,(stem,t.get_text(),t.get_fontsize())
    fig.savefig(base/'work'/(stem+'.png'),dpi=165)
    plt.close(fig)
