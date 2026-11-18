import numpy as np
import pandas as pd
import panel  as pn

import hvplot.pandas
import holoviews as hv
from holoviews import dim, opts

hv.extension("bokeh")
pn.extension()


# HELPER FUNCTIONS


COLORDICT = {# tissues           
                        "lung":  '#ffff33',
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
                        "other": '#999999',
            # study
                        "Qian et al": "#e41a1c",
                        "Azizi et al": "#377eb8"}
CELLDIM = hv.dim("cell_type").categorize(COLORDICT, default="#555555")
TISSUEDIM = hv.dim("tissue").categorize(COLORDICT, default="#555555")

############################################################
#                        DATA LOADING                      #
############################################################


@pn.cache # only read data once
def get_UMAP_data():
    """read umap data from csv file"""
    df = pd.read_csv("data/raw_umap.csv", index_col=0)
    return df

@pn.cache # only read data once
def get_combination_counts(data, by):
    """get number of cells/donors per tissue-celltype combination"""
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

@pn.cache
def get_lasso_results():
    """read files with lasso results"""
    alphas = pd.read_csv("data/all_alphas.csv", index_col=0)
    coeffs = pd.read_csv("data/all_coeffs.csv", index_col=0)
    #train_preds = pd.read_csv("data/all_train_preds.csv", index_col=0)
    test_preds = pd.read_csv("data/all_test_preds.csv", index_col=0)
    ages = pd.read_csv("data/all_ages.csv", index_col=0)
    significant_genes = pd.read_csv("data/all_significant_genes.csv", index_col=0)
    metrics = pd.read_csv("data/individual_metrics.csv", index_col=0)
    return {"alpha": alphas,
            "coeffs": coeffs,
            #"train_preds": train_preds,
            "test_preds": test_preds,
            "ages": ages,
            "significant_genes": significant_genes,
            "metrics": metrics}

def read_gene_data():
    genes = pd.read_csv("data/gene_counts.csv", index_col=0)
    non_zero_coeffs = pd.read_csv("data/non_zero_coeffs.csv", index_col=0)
    return genes, non_zero_coeffs



############################################################
#                    PLOTTING FUNCTIONS                    #
############################################################
# for data overview (UMAP + bars)
def plot_Umap(data, color_var):
    """plot UMAP colored by color_var"""
    colors = [COLORDICT[x] for x in data[color_var].unique()]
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
    return overlay

def plot_distribution_bar(df, plot_var, color_var, by, w=500, h=150):
    """plot cell/donor counts per tissue/cell type, stack/group by color_var"""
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
              "cmap":           COLORDICT,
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
    """arrange bar graphs of cell/donor counts in tabs"""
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

# for QC (scatter and histograms)
def QC_scatter(data):
    """create scatter of nfeat by ncount colored by mtpercent"""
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
    """make histograms of mtpct, ncount, nfeat"""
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

# Lasso results
def lasso_scatter(preds, metrics, by, color_by, selected_celltypes, selected_tissues):
    """create lasso prediction vs true age scatter plots"""
    if color_by == "tissue": c=TISSUEDIM
    else: c=CELLDIM

    if by=="tissue":
        # sep by tissue, color by celltype
        b = "cell_type"
        sel = selected_tissues
        other = "cell_type"
        o = selected_celltypes
    elif by=="cell_type":
        b = "tissue"
        sel = selected_celltypes
        other = "tissue"
        o = selected_tissues

    # identity line - TODO: label clearly
    id_line = hv.Curve([(20,20), (100,100)]).opts(line_dash="dashed", color="#C9C9C9", line_width=1.5)

    # aggregate plots
    ncol=3
    plot_list = []
    for x in preds[by].unique():
        if not x in sel: continue # skip non-selected
        if len(plot_list)%ncol != 0: 
            #legend_indicator = False
            #legend_loc = False
            ylabel = ""
        else: 
            ylabel = "median predicted age (test set)"
            #legend_indicator = True
            #legend_loc = "bottom"
        r = metrics[(metrics[by]==x) & (metrics[other].isin(o))]["pearson_corr"].mean()
        s = metrics[(metrics[by]==x) & (metrics[other].isin(o))]["lin_slope"].mean()
        i = metrics[(metrics[by]==x) & (metrics[other].isin(o))]["intercept"].mean()

            
        p = preds[(preds[by]==x) &
                  (preds[other].isin(o))].hvplot(kind="scatter", x="true_age", y="median", 
                                by=b, color=c, hover_cols=["true_age", "donor", "median", "cell_type"], 
                                size=20, line_color = "black", line_width=0.75,
                                ylabel = ylabel, title=x,
                                xlabel="true chronological age", marker="circle", responsive=True, aspect=1,
                                min_height=150, max_height=500, legend="bottom", legend_opts={"click_policy": "hide"},
                                legend_cols=3)
        p.opts(hover_tooltips=[("donor", "@donor"), ("age", "@true_age"),
                               ("prediction", "@median"), ("cell type", "@cell_type")],
                default_tools=[], tools=["save", "hover"])


        slope = hv.Curve([(20,20*s+i), (100,100*s+i)]).opts(line_dash="dashed", color="#000000", line_width=1.5)
        # TODO: label
        corr = hv.Text(35, 95, f'r = {r:.3f}')
        plot_list.append(slope*id_line*p*corr)
    layout = hv.Layout(plot_list).cols(ncol)
    
    return layout # todo: move legend to free plot at the end

# TODO: alphas and shit

# gene explorer
def make_gene_bars(genes, var):
    return hv.Bars(genes, vdims=[var], kdims=["tissue", "cell_type"])\
        .opts(responsive=True, min_height=300, xrotation=35,
              color="cell_type", cmap=COLORDICT, show_legend=False,
        tools=["tap", "hover"], default_tools=[], max_width=500, max_height=500)



############################################################
#                     LAYOUT DEFINITIONS                   #
############################################################
from holoviews import streams

cells_df = get_UMAP_data()
distr_by_donor = get_combination_counts(cells_df, "donor")
distr_by_cell = get_combination_counts(cells_df, "cell")

m = 20 # margin


############################################################
#                   UMAP and distribution                  #
############################################################
color_by_select = pn.ui.Select(label='color by', 
                               value="tissue", 
                               options=['tissue', 'cell_type', "study"])

umap = pn.bind(plot_Umap, data=cells_df, color_var=color_by_select)

bar_tabs = pn.bind(make_bar_tabs, 
                   distr_by_donor=distr_by_donor, 
                   distr_by_cell=distr_by_cell,
                   color_var=color_by_select)
# make bars available as floatpanel:
float_bars = pn.ui.FloatPanel(pn.ui.Paper(bar_tabs, width=350, margin=m, height=500), 
                              contained=False, status="closed",
                              name="distribution", width=350, height=500) 
#todo: button closing it again and updating status


float_button = pn.ui.Button(label="show distribution")

def pop_out(button):
    float_bars.status="normalized"

float_button.on_click(pop_out)




distribution_overview = pn.ui.Column(pn.ui.Row(umap, bar_tabs, sizing_mode="stretch_both", margin=m, max_height=500), margin=m,
                                     sizing_mode="stretch_both")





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

qc_overview = pn.ui.Row(qc_scatter, hist_dmap, margin=m, max_height=500)


############################################################
#                       lasso plots                        #
############################################################
lasso_data = get_lasso_results()
tissue_multiselect = pn.ui.MultiSelect(label="tissues", value=["breast", "lung", 
                                                                 "ovary", "colorectum", 
                                                                 "liver", "skin epidermis",
                                                                 "uvea"],
                                                        options=["breast", "lung", 
                                                                 "ovary", "colorectum", 
                                                                 "liver", "skin epidermis",
                                                                 "uvea"])
celltype_multiselect = pn.ui.MultiSelect(label="cell types", value=["TCD4", "TCD8",
                                                                      "B cell", "mononuclear phagocyte"],
                                                            options=["TCD4", "TCD8",
                                                                      "B cell", "mononuclear phagocyte"])


matrix = pn.bind(lasso_scatter, preds=lasso_data["test_preds"],
                 metrics=lasso_data["metrics"],
                 by="tissue",
                 color_by=color_by_select,
                 selected_tissues=tissue_multiselect,
                 selected_celltypes=celltype_multiselect)
# lasso_scatter(preds=lasso_data["test_preds"], metrics=lasso_data["metrics"], by="tissue", selected_celltypes=["TCD4", "TCD8"], selected_tissues=["breast", "lung"])
table = pn.pane.DataFrame(lasso_data["metrics"].loc[:,["tissue", "cell_type", "RMSE", 
                                                       "pearson_corr", "corr_pval", "lin_slope", "Rsq", "intercept", "n_donors"]], 
                          index=False, sizing_mode="stretch_both", max_height=800, min_height=500
                          )
lasso_tab = pn.ui.Column(pn.pane.HoloViews(matrix), table, margin=m, sizing_mode="stretch_both")


############################################################
#                      gene explorer                       #
############################################################
genes, coeffs = read_gene_data()
plot = make_gene_bars(genes, "non_zero_coeffs")


#plot = hv.Bars(genes, vdims=["non_zero_coeffs"], kdims=["tissue", "cell_type"])\
#        .opts(responsive=True, min_height=300, xrotation=35,
#              color="cell_type", cmap=cdict, show_legend=False,
#        tools=["tap", "hover"], default_tools=[]).opts(responsive=True, min_height=300, xrotation=35)

#tap = streams.Tap(source=plot)


#@pn.depends(tap.param.x, tap.param.y)
def show_filtered_df(x,y):
    if isinstance(x, float):
        print("x is wrong")
        x=None
        #tap.update(x=None, y=None)

    if not (x==None):
        t, c = x
        if y>genes[(genes.tissue==tap.x[0]) & (genes.cell_type==tap.x[1])]["non_zero_coeffs"].values[0]:
            print("clicked outside bar")
            #tap.update(x=None, y=None)
    
    if x == None: 
        print("stream not instanced")
        sorted = coeffs.groupby(["variable"])["value"].mean().sort_values(key=abs, ascending=False)#.hvplot.table()
        frame = pd.DataFrame({"gene": sorted.index, "avg coeff": sorted})
    else:
        print("nice")
        t, c = x
        filtered = coeffs[(coeffs["tissue"]==t) & (coeffs["cell_type"]==c)].groupby("variable")["value"].mean().sort_values(key=abs, ascending=False) 
        frame = pd.DataFrame({"gene": filtered.index, "avg coeff": filtered})
    return frame.hvplot.table()

#@pn.depends(tap.param.x, tap.param.y)
#def print_stream(x, y):
    return pn.ui.panel(f"x={x}, y={y}")

sorted = coeffs.groupby(["variable"])["value"].mean().sort_values(key=abs, ascending=False)
frame = pd.DataFrame({"gene": sorted.index, "avg coeff": sorted})
gen = pn.ui.Row(plot, pn.pane.DataFrame(frame), margin=m)









############################################################
#                        page setup                        #
############################################################
tabs = pn.ui.Tabs(("QC", qc_overview),
                  ("Overview", distribution_overview),
                  ("Model Eval", lasso_tab),
                  ("Gene explorer", gen))

sidebar = pn.ui.Column(color_by_select,
                    tissue_multiselect,
                    celltype_multiselect, 
                    float_button,
                    margin=m)

page = pn.ui.Page(
    theme_toggle=False,
    main = [tabs, float_bars],
    header=[],
    sidebar=[sidebar],
    sidebar_variant="permanent",
    title="scRNA Immunosenescence Analysis"
)

if pn.state.served:
    page.servable()