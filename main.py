import numpy as np
import pandas as pd
import panel  as pn

import hvplot.pandas
import holoviews as hv
from holoviews import dim, opts

hv.extension("bokeh")
pn.extension()


# HELPER FUNCTIONS
@pn.cache # only read data once
def get_UMAP_data():
    df = pd.read_csv("data/raw_umap.csv")
    return df

cdict = {"lung":  '#ffff33',
                        "breast": '#377eb8',
                        "skin epidermis": '#4daf4a',
                        "liver": '#984ea3',
                        "uvea": '#ff7f00',
                        "blood": '#e41a1c',
                        "colorectum": '#a65628',
                        "ovary": '#f781bf',
            # cell types            
                        "mononuclear phagocyte":  '#984ea3',
                        "B cell": '#377eb8',
                        "T cell": '#e41a1c',
                        "TCD4": '#e41a1c',
                        "TCD8": "#f781bf",
                        "other": '#999999',
            # tumor status
                        "yes":  '#e41a1c',
                        "no": '#377eb8',
                        "other": '#999999'}


@pn.cache # only read data once
def get_combination_counts(data, by):
    # get counts by combination
    df = pd.DataFrame(columns=["cell_type", "tissue", by])
    cells_list = data["cell_type"].unique()
    if by=="donor": cells_list = cells_list[cells_list!="other"]
    for c in cells_list:
        for t in data["tissue"].unique():
            match by:
                case "cell":
                    df.loc[len(df)] = [c, t, sum((data["cell_type"]==c) 
                                                & (data["tissue"]==t))]
                case "donor":
                    unique_donors = data.groupby(["cell_type", "tissue"])["donor_id"].unique()[c][t]
                    for x in unique_donors:
                        df.loc[len(df)] = [c, t, x]
                    
                    
    return df




# PLOTTING FUNCTIONS
def plot_Umap(data, color_var):
    colors = [cdict[x] for x in data[color_var].unique()]
    # todo convert to dim
    overlay = data.hvplot("Umap_1", "Umap_2", by=color_var, kind="scatter", 
                            color=colors,
                               size=1, hover=False,
                               #hover_cols=["age", "cell_type", "sample_type"],
                               #hover_tooltips=[("age", "@age"), ("cell type", "@cell_type"), ("sample type", "@sample_type")],
                               legend="top", legend_cols=4,
                               responsive=True, aspect=1, min_height=200, min_width=200,
                               #frame_height=500, frame_width=500,
                               yaxis=None, xaxis=None,
                               legend_opts={"click_policy": "hide"}#, 'title': ""}
                               ).opts(default_tools=[], tools=["reset"])
    # TODO: dynamic sizing
    return overlay




def plot_distribution_bar(df, plot_var, color_var, by, w=500, h=150):
    if by == "donor":
            formatter = "%d"
    else:
            formatter = "%0.0f" # TODO fix
    kwargs = {"default_tools":  [],
              "yformatter":     formatter,
              "xrotation":      35,
              "show_legend":    False,
              "xlabel":         "",
              "tools":          ["hover", "save"],
              "cmap":           cdict,
              "multi_level":    False, 
              "responsive":     True, 
              "min_height":     175, 
              "min_width":      200,
              "title":          f"{plot_var.replace("_"," ")} distribution by {by}",
              "ylabel":         f"{by}s",
              "axiswise":       True # prevent errors
              #"width": 500,
              #"height": 250
              }
    

    # make individual plots then assemble
    if color_var == plot_var: # don't stack bars
            match by:
                case "cell":
                    bars = hv.Bars(df, kdims=[plot_var]).aggregate(function=np.sum)
                case "donor":
                    bars = hv.Bars(df.groupby([plot_var])["donor"].nunique(), kdims=[plot_var])
            bars.opts(color=color_var, 
                      hover_tooltips=[(f"{by}s", f"@{by}")],
                      **kwargs)
    else: # stack bars
            match by:
                case "cell": 
                    stack = True
                    bars = hv.Bars(df, kdims=[plot_var, color_var])
                case "donor":
                    stack = False
                    bars = hv.Bars(df.groupby([plot_var, color_var])["donor"].nunique(), kdims=[plot_var, color_var])
    
                    
            
            bars.opts(stacked=stack,
                      hover_tooltips=[(color_var.replace("_", " "), f"@{color_var}"), 
                                      (f"{by}s", f"@{by}")],
                      **kwargs)

    return bars
    # TODO: tumor as color by
    # TODO: bar ordering
    # TODO: on tap show donor names or seomthing, and cell nr??






def make_bar_tabs(distr_by_donor, distr_by_cell, color_var):
    donor_bars = pn.Column(plot_distribution_bar(distr_by_donor, plot_var="tissue", 
                            color_var=color_var, by="donor"),
                           plot_distribution_bar(distr_by_donor, plot_var="cell_type", 
                            color_var=color_var, by="donor"))
    cell_bars = pn.Column(plot_distribution_bar(distr_by_cell, plot_var="tissue", 
                            color_var=color_var, by="cell"),
                          plot_distribution_bar(distr_by_cell, plot_var="cell_type", 
                            color_var=color_var, by="cell"))
    
    return pn.ui.Tabs(
        ("by donor", donor_bars),
        ("by cell", cell_bars)
    )





def QC_scatter(data):
    import hvplot.pandas
    from bokeh.models import NumeralTickFormatter
    def format_axes(plot):
        plot.state.yaxis.formatter = NumeralTickFormatter(format="0,0")
        plot.state.xaxis.formatter = NumeralTickFormatter(format="0,0")
    # nfeat = genes per cell
    # ncount = transcripts/count per cell
    scatter = data.hvplot.points(y="nfeat_RNA", x="ncount_RNA",
                                  responsive=True, aspect=1,
                                  min_width=200, min_height=200,
                                  color="mt_pct", colorbar=True, cmap="viridis",
                                  size=1,
                                  xlabel="transcripts per droplet", ylabel="genes per droplet",
                                  clabel="% mitochondrial genes", 
                                  title="transcripts and genes per droplet, by % mitochondrial genes",
                                  toolbar="above", tools=["lasso_select"],
                                  xformatter=NumeralTickFormatter(format="0.0a"),
                                  yformatter=NumeralTickFormatter(format="0.0a"))
    return scatter
# TODO: range limit and counter would be cool? then move colorbar to the range tool
# TODO: toolbar location



def QC_hist(data):
    from bokeh.models import NumeralTickFormatter
    # TODO: label, tools, density?
    hist = data.hvplot.hist(y=["mt_pct", "ncount_RNA", "nfeat_RNA"], subplots=True,
                            fields={
                                'mt_pct': '% mitochondrial genes',
                                'ncount_RNA': 'transcripts per droplet',
                                'nfeat_RNA': 'genes per droplet'
                            },
                            ylabel="cells",
                            xformatter=NumeralTickFormatter(format="0.0a"), 
                            yformatter=NumeralTickFormatter(format="0.0a"),
                            shared_axes=False,
                            responsive=True, min_height=175, min_width=100,
                            toolbar="above", tools = ["lasso_select"]
                            ).cols(1)
    return hist.opts(toolbar=None)
    # TODO: link with tap tool??





# LAYOUT DEFINITIONS
from holoviews import streams

cells_df = get_UMAP_data()
distr_by_donor = get_combination_counts(cells_df, "donor")
distr_by_cell = get_combination_counts(cells_df, "cell")


############################################################
#                   UMAP and distribution                  #
############################################################
color_by_select = pn.ui.Select(label='color by', 
                               value="cell_type", 
                               options=['tissue', 'cell_type'])

umap = pn.bind(plot_Umap, data=cells_df, color_var=color_by_select)

bar_tabs = pn.bind(make_bar_tabs, 
                   distr_by_donor=distr_by_donor, 
                   distr_by_cell=distr_by_cell,
                   color_var=color_by_select)

distribution_overview = pn.Column(color_by_select, 
                                  pn.Row(umap, bar_tabs))





############################################################
#                        QC section                        #
############################################################
qc_scatter = QC_scatter(cells_df)
select_stream = streams.Selection1D(source=qc_scatter)

def filter_QC_hist(index):
    if index:
        selected = cells_df.iloc[index]
    else:
        selected = cells_df
    return QC_hist(selected)

hist_dmap = hv.DynamicMap(filter_QC_hist, streams=[select_stream])

qc_overview = pn.Row(qc_scatter, hist_dmap)





############################################################
#                        page setup                        #
############################################################
page = pn.ui.Page(
    main = [distribution_overview, qc_overview]
    #header=[selected],
    #sidebar=[art],
    #logo='https://github.com/allisonhorst/palmerpenguins/raw/main/man/figures/logo.png',
    #title="Palmer Penguins"
)

if pn.state.served:
    page.servable()