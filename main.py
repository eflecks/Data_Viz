import numpy as np
import pandas as pd
import panel  as pn
import param

import hvplot.pandas
import holoviews as hv
from holoviews import dim, opts
from bokeh.palettes import Colorblind, Category20, Muted, Blues, Greens, Purples, YlOrBr

hv.extension("bokeh")
pn.extension()
#pn.config.respect_explicit_sizing=True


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
                        "tumor":  '#e41a1c',
                        "normal": '#377eb8',
                        "lymphnode": '#999999',
            # study
                        "Qian et al": "#e41a1c",
                        "Azizi et al": "#377eb8",
                        "Zilionis et al": '#a65628',
                        "HLCA": '#ffff33',
                        "Zheng et al": '#984ea3',
                        "SoleBoldo et al": '#4daf4a',
                        "Geistlinger et al": '#ff7f00',
                        "Durante et al": '#f781bf',
                        "Jerby et al": "#999999",
                        "Ma et al": "#999999",
                        "Karaayavaz et al": "#999999",
                        "Tirosh et al": "#999999",
                        "Nieto et al 2021": "#999999",
            # sex
                        "male": "#377eb8", 
                        "female": "#f781bf", 
                        "unknown": "#999999"}
CELLDIM = hv.dim("cell_type").categorize("Set1", default='#999999')
TISSUEDIM = hv.dim("tissue").categorize(COLORDICT, default='#999999')
SEXDIM = hv.dim("sex").categorize({"male": "#377eb8", "female": "#f781bf"}, default = '#999999')
LOWL_CDICT = {"TCD4_naive": '#238b45',
                        "TCD4_reg":   '#74c476',
                        "TCD4_ex":  '#bae4b3',
                        "TCD4_em":   '#edf8e9',
                        "TCD8_naive": '#3182bd',
                        "TCD8_ex": '#9ecae1',
                        "TCD8_em": '#deebf7'
                        }

def get_colordict(items, pal=None):
    num_items = len(items)
    if num_items<9:
        palette = Muted
    else: palette = Category20
    if not pal==None:
        palette = pal

    dict = {}
    for i, item in enumerate(items):
        if (item=="other") or (item=="unknown"):
            dict[item] = "#999999"
        elif item=="female": 
            dict[item] = "#f781bf"
        elif item=="male":
            dict[item] = "#377eb8"
        else: dict[item] = palette[num_items][i]
    return dict


@pn.cache # only read data once
def get_UMAP_data():
    """read umap data from csv file"""
    df = pd.read_csv("data/raw_umap.csv")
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

@pn.cache
def get_all_tissue_lasso_data():
    test_preds = pd.read_csv("data/all_tissues_test_preds_noCV_gr.csv", index_col=0)
    #metrics = pd.read_csv("")

@pn.cache
def get_graph_data():
    Edge_df = pd.read_csv("data/edges.csv", index_col=0)
    Node_df = pd.read_csv("data/nodes.csv", index_col=0)

    return {"edges": Edge_df,
            "nodes": Node_df}

@pn.cache
def get_pathway_freqs():
    return pd.read_csv("data/pathways_freqs.csv", index_col=0)


class scRNAViewer(param.Parameterized):
    UMAP_data = get_UMAP_data()
    lasso_data = get_lasso_results()
    graph_data = get_graph_data()
    pathways = get_pathway_freqs()

    color_var_options = ["cell_type", "tissue", "sex", "sample_type", "study"]
    cdict = {}
    for var in color_var_options:
        cdict[var] = get_colordict(list(UMAP_data[var].unique()))
    cdict["healthy_flag"] = get_colordict(list(lasso_data["test_preds"]["healthy_flag"].unique()))
   

    color_by = param.Selector(default="cell_type", 
                              objects=color_var_options) # age doesn't really work (non-categorical)
    selected_cell_types = param.ListSelector(objects=["TCD4", "TCD8", "B cell", 
                                                      "mononuclear phagocyte"])
    selected_tissues = param.ListSelector(objects=["lung", "blood", "breast", 
                                                   "uvea", "ovary", "colorectum", 
                                                   "liver", "skin epidermis"])
    age_range = param.Range(default=(20,100), bounds=(20,100))

    lasso_by = param.Selector(default="tissue", objects=["tissue", "cell_type", "none"])

    graph_threshold = param.Number(default=0.25, bounds=(0,1))

    import itertools
    celltypes = ["TCD4", "TCD8", "B cell", "mononuclear phagocyte"]
    tissues = ["lung", "breast", "uvea", "ovary", "colorectum", 
               "liver", "skin epidermis"]
    combos = [f"{t}_{c}" for t,c in list(itertools.product(tissues, celltypes))]
    selected_combo_1 = param.Selector(objects = combos)
    selected_combo_2 = param.Selector(objects = combos)


    
    @param.depends("selected_cell_types", "selected_tissues", "color_by", "age_range")
    def distribution_bars(self, plot_var, by):
        from bokeh.models import NumeralTickFormatter
        cmap = self.cdict[self.color_by]
        #plot_var, by = "cell_type", "donor"
        if by == "donor":
                    formatter = "%d"
        else:
                    formatter = NumeralTickFormatter(format="0.0a")
        kwargs = {"default_tools":  [],
                      "yformatter":     formatter,
                      "xrotation":      35,
                      "show_legend":    False,
                      "xlabel":         "",
                      "tools":          ["hover", "save"],
                      "cmap":           cmap,
                      "multi_level":    False, 
                      "responsive":     True, 
                      "min_height":     150, 
                      "min_width":      200,
                      "title":          f"{plot_var.replace("_"," ")} distribution by {by}",
                      "ylabel":         f"{by}s",
                      "axiswise":       True, # prevent errors
                      #"aspect":0.5
                      #"width": 500,
                      #"height": 250
                      }
        data = self.UMAP_data
        
        # get data group counts (grouped by: tissue or cell_type and color_var)
        if not ((self.selected_cell_types == None) or (self.selected_cell_types==[])): 
            data = data.filter(cond=data.cell_type.isin(self.selected_cell_types))

        if not ((self.selected_tissues == None) or (self.selected_tissues==[])):
            data = data.filter(cond=data.tissue.isin(self.selected_tissues))

        if self.age_range != (20, 100):
            data = data.filter(cond=(data.age>self.age_range[0])&(data.age<self.age_range[1]))
            

        # make bar chart
        if plot_var==self.color_by:
            # no stacking or grouping
            match by:
                case "cell":
                    bars = hv.Bars(data.groupby([plot_var])["donor_id"].count(), kdims=[plot_var])
                case "donor":
                    bars = hv.Bars(data.groupby([plot_var])["donor_id"].nunique(), kdims=[plot_var])
            bars.opts(color=self.color_by, hover_tooltips=[(f"{by}s", f"@donor_id")], **kwargs)

        else: # stack bars
            match by:
                case "cell": 
                    stack = True
                    bars = hv.Bars(data.groupby([plot_var, self.color_by])["donor_id"].count(), 
                                   kdims=[plot_var, self.color_by])
                case "donor":
                    stack = False
                    bars = hv.Bars(data.groupby([plot_var, self.color_by])["donor_id"].nunique(), 
                                   kdims=[plot_var, self.color_by])
            
                            
                    
            bars.opts(stacked=stack,
                      hover_tooltips=[(self.color_by.replace("_", " "), f"@{self.color_by}"), 
                                              (f"{by}s", f"@donor_id")], **kwargs)
            
        return pn.pane.HoloViews(bars, sizing_mode="stretch_both")

    def cell_bars(self):
        by_cell = pn.Column(self.distribution_bars(plot_var="cell_type", by="cell"),
                         self.distribution_bars(plot_var="tissue", by="cell"),
                          
                      sizing_mode="stretch_width", max_height=500)
        return by_cell

    def donor_bars(self):
        by_donor = pn.Column(self.distribution_bars(plot_var="cell_type", by="donor"),
                          self.distribution_bars(plot_var="tissue", by="donor"),
                          
                      sizing_mode="stretch_width", max_height=500)
        return by_donor

    @param.depends("selected_cell_types", "selected_tissues", "age_range")
    def lowl_celltype_bars(self):
        from bokeh.models import NumeralTickFormatter
        
                    #formatter = "%d"
                    #formatter = NumeralTickFormatter(format="0.0a")
        kwargs = {"default_tools":  [],
                      "yformatter":     "%d",
                      "xrotation":      35,
                      "show_legend":    False,
                      "xlabel":         "",
                      "tools":          ["hover", "save"],
                      "cmap":           LOWL_CDICT,
                      "multi_level":    False, 
                      "responsive":     True, 
                      "min_height":     150, 
                      "min_width":      200,
                      #"ylabel":         f"{"cells"}s",
                      "axiswise":       True, # prevent errors
                      #"aspect":0.5
                      #"width": 500,
                      #"height": 250
                      }
        data = self.UMAP_data
        
        
        # get data group counts (grouped by: tissue or cell_type and color_var)
        if not ((self.selected_cell_types == None) or (self.selected_cell_types==[])): 
            data = data.filter(cond=data.cell_type.isin(self.selected_cell_types))

        if not ((self.selected_tissues == None) or (self.selected_tissues==[])):
            data = data.filter(cond=data.tissue.isin(self.selected_tissues))

        if self.age_range != (20, 100):
            data = data.filter(cond=(data.age>self.age_range[0])&(data.age<self.age_range[1]))

        #cdict["low_level_celltypes"] = {}
        
            #for ct in UMAP_data.cell_type.unique():
            #    if ct=="other": continue
           #     match ct:
                #    case "TCD4": palette = Greens
             #       case "TCD8": palette = Blues        
              #  lowl = UMAP_data[UMAP_data.cell_type==ct].low_level_celltypes.unique()
              #  print(lowl)
               # cdict["low_level_celltypes"] = cdict["low_level_celltypes"] | get_colordict(lowl, palette)

        plot_list = []
        for ct in ["TCD4", "TCD8"]:
            d = data[data.cell_type==ct]
            bars = hv.Bars(d.groupby("tissue")["low_level_celltypes"].value_counts()/d.groupby("tissue")["donor_id"].count(), 
                                        kdims=["tissue", "low_level_celltypes"])
            bars.opts(stacked=True, title=ct, **kwargs)

            plot_list.append(bars)
            layout = hv.Layout(plot_list).cols(2)
        return layout



    
    @param.depends("selected_cell_types", "selected_tissues", "color_by", "age_range")
    def UMAP_plot(self):
        """plot UMAP colored by color_var"""
        # get data group counts (grouped by: tissue or cell_type and color_var)
        data = self.UMAP_data
                
        # get data group counts (grouped by: tissue or cell_type and color_var)
        if not ((self.selected_cell_types == None) or (self.selected_cell_types==[])): 
            data = data.filter(cond=data.cell_type.isin(self.selected_cell_types))
        
        if not ((self.selected_tissues == None) or (self.selected_tissues==[])):
            data = data.filter(cond=data.tissue.isin(self.selected_tissues))

        if self.age_range != (20, 100):
            data = data.filter(cond=(data.age>self.age_range[0])&(data.age<self.age_range[1]))

        cmap = self.cdict[self.color_by]
        colors = [cmap[x] for x in data[self.color_by].unique()]
        overlay = data.hvplot("Umap_1", "Umap_2", by=self.color_by, kind="scatter", 
                                     color=colors,
                                        size=1, alpha=0.1, hover=False,
                                        #hover_cols=["age", "cell_type", "sample_type"],
                                        #hover_tooltips=[("age", "@age"), ("cell type", "@cell_type"), ("sample type", "@sample_type")],
                                        legend="top", legend_cols=3,
                                        responsive=True, aspect=1, min_height=200, min_width=200,
                                        max_height=500,
                                        #frame_height=500, frame_width=500,
                                        yaxis=None, xaxis=None,
                                        legend_opts={"click_policy": "hide"}#, 'title': ""}
                                        ).opts(default_tools=[], tools=["reset"])
        return overlay

    @param.depends("selected_cell_types", "selected_tissues", "age_range")
    def age_hist(self):
        from bokeh.models import NumeralTickFormatter
        # get data
        data = self.UMAP_data
        if not ((self.selected_cell_types == None) or (self.selected_cell_types==[])): 
            data = data.filter(cond=data.cell_type.isin(self.selected_cell_types))       
        if not ((self.selected_tissues == None) or (self.selected_tissues==[])):
            data = data.filter(cond=data.tissue.isin(self.selected_tissues))

        # by cell
        hist = hv.Histogram(np.histogram(data["age"].dropna(), 
                                         bins=int((max(data["age"])-min(data["age"])))))
        hist_by_donor = hv.Histogram(np.histogram([age for age in data.dropna().groupby("donor_id")["age"].mean()],
                                     bins=int((max(data["age"])-min(data["age"])))))
        hist.opts(height=100, toolbar=None, ylabel="", xlabel="", axiswise=True, 
                         title="ages by cell", 
                         yformatter = NumeralTickFormatter(format="0a"), default_tools=[], 
                         tools=["hover"],
                         color=hv.dim('x').bin(bins=[min(data["age"]), self.age_range[0], 
                                                     self.age_range[1], max(data["age"])], 
                                               labels=['#DDDDDD', 'blue', '#DDDDDD']))
        hist_by_donor.opts(height=100, toolbar=None, ylabel="", xlabel="", axiswise=True, 
                         title="ages by donor", 
                         yformatter = NumeralTickFormatter(format="0a"), default_tools=[], 
                         tools=["hover"],
                         color=hv.dim('x').bin(bins=[min(data["age"]), self.age_range[0], 
                                                     self.age_range[1], max(data["age"])], 
                                               labels=['#DDDDDD', 'blue', '#DDDDDD']))

        return pn.ui.Column(pn.pane.HoloViews(hist, width=300), pn.pane.HoloViews(hist_by_donor, width=300))


    
    @param.depends("selected_cell_types", "selected_tissues", "color_by", "age_range", "lasso_by")
    def lasso_plots(self):
        """create lasso prediction vs true age scatter plots"""
        by = self.lasso_by
        if self.color_by=="sample_type": c="healthy_flag"
        else: c= self.color_by

        alert = pn.ui.Alert(title="Note", object="blood has too few donors to do a regression", 
                            severity="info", closed=True)
        alert2 = pn.ui.Alert(title="Note", object="sample_type doesn't apply to by-donor data, showing patient healthy status instead", 
                                    severity="info", closed=not (self.color_by=="sample_type"))

        # get data
        preds = self.lasso_data["test_preds"]
        metrics = self.lasso_data["metrics"]

        # TODO: fill in healthy_flag nans with unknown and maybe replace yes/no with healthy/cancer
        
        if not ((self.selected_cell_types == None) or (self.selected_cell_types==[])): 
            preds = preds.filter(cond=preds.cell_type.isin(self.selected_cell_types))
            metrics = metrics.filter(cond=metrics.cell_type.isin(self.selected_cell_types))
                
        if not ((self.selected_tissues == None) or (self.selected_tissues==[])):
            if "blood" in self.selected_tissues: alert.closed=False
            else: alert.closed=True
            preds = preds.filter(cond=preds.tissue.isin(self.selected_tissues))
            metrics = metrics.filter(cond=metrics.tissue.isin(self.selected_tissues))

        if self.age_range != (20, 100):
            preds = preds.filter(cond=(preds.true_age>self.age_range[0])&(preds.true_age<self.age_range[1]))
         
        # identity line - TODO: label clearly
        id_line = hv.Curve([(20,20), (100,100)]).opts(line_dash="dashed", color="#C9C9C9", line_width=1.5)
         
        # aggregate plots
        ncol=4
        plot_list = []

        cmap = self.cdict[c]
        colors = hv.dim(c).categorize(cmap)

        if by == "none":
            r = metrics["pearson_corr"].mean()
            s = metrics["lin_slope"].mean()
            i = metrics["intercept"].mean()
            
                        
            p = preds.hvplot(kind="scatter", x="true_age", y="median", 
                            by=c, color=colors, 
                            hover_cols=["true_age", "donor", "median", "cell_type"], 
                            size=20, line_color = "black", line_width=0.75,
                            ylabel = "median predicted age (test set)", title="test predictions",
                            xlabel="true chronological age", marker="circle", responsive=True, 
                            aspect=1,
                            min_height=250, max_height=500, frame_height=500, legend="bottom", legend_opts={"click_policy": "hide"},
                            legend_cols=2)
            p.opts(hover_tooltips=[("donor", "@donor"), ("age", "@true_age"),
                                   ("prediction", "@median"), ("cell type", "@cell_type")],
                    default_tools=[], tools=["save", "hover"])
                     
                     
            slope = hv.Curve([(20,20*s+i), (100,100*s+i)]).opts(line_dash="dashed", color="#000000", line_width=1.5)
                        # TODO: label
            corr = hv.Text(35, 95, f'r = {r:.3f}')

            return slope*id_line*p*corr
        
        for x in preds[by].unique(): # make plot for each category in "by"                

            # remove labels except for first in row
            if len(plot_list)%ncol != 0: ylabel = ""
            else: ylabel = "median predicted age (test set)"

            # get average metrics
            r = metrics[(metrics[by]==x)]["pearson_corr"].mean()
            s = metrics[(metrics[by]==x)]["lin_slope"].mean()
            i = metrics[(metrics[by]==x)]["intercept"].mean()

            
            p = preds[(preds[by]==x)].hvplot(kind="scatter", x="true_age", y="median", 
                            by=c, color=colors, 
                            hover_cols=["true_age", "donor", "median", "cell_type"], 
                            size=20, line_color = "black", line_width=0.75,
                            ylabel = ylabel, title=x,
                            xlabel="true chronological age", marker="circle", responsive=True, aspect=1,
                            min_height=250, max_height=500, frame_height=200, legend="bottom", legend_opts={"click_policy": "hide"},
                            legend_cols=2)
            p.opts(hover_tooltips=[("donor", "@donor"), ("age", "@true_age"),
                                   ("prediction", "@median"), ("cell type", "@cell_type")],
                   default_tools=[], tools=["save", "hover"])
         
         
            slope = hv.Curve([(20,20*s+i), (100,100*s+i)]).opts(line_dash="dashed", color="#000000", line_width=1.5)
                # TODO: label
            corr = hv.Text(35, 95, f'r = {r:.3f}')
            plot_list.append(slope*id_line*p*corr)
            layout = hv.Layout(plot_list).cols(ncol)
             
        return pn.ui.Column(alert2, alert, pn.pane.HoloViews(layout)) # todo: move legend to free plot at the end

    @param.depends("selected_cell_types", "selected_tissues", "color_by")
    def lasso_table(self):
        metrics = self.lasso_data["metrics"]
        if not ((self.selected_cell_types == None) or (self.selected_cell_types==[])): 
            metrics = metrics.filter(cond=metrics.cell_type.isin(self.selected_cell_types))
        if not ((self.selected_tissues == None) or (self.selected_tissues==[])):
            metrics = metrics.filter(cond=metrics.tissue.isin(self.selected_tissues))
        table = pn.pane.DataFrame(metrics.loc[:, ["tissue", "cell_type", 
                                                  "RMSE", 
                                                  "pearson_corr", "corr_pval", 
                                                  "lin_slope", "Rsq", "intercept", 
                                                  "n_donors"]], 
                    index=False, sizing_mode="stretch_both", max_height=800, min_height=500)
        return table


    @param.depends("selected_cell_types", "selected_tissues", "color_by", "graph_threshold")
    def model_graph(self):
        Edge_df = self.graph_data["edges"]
        Node_df = self.graph_data["nodes"]


        import networkx as nx
        G = nx.Graph()
        for i in range(28):
            if not ((self.selected_cell_types == None) or (self.selected_cell_types==[])): 
                if not (Edge_df.index[i].split("_")[1] in self.selected_cell_types): continue

            if not ((self.selected_tissues == None) or (self.selected_tissues==[])):
                if not (Edge_df.index[i].split("_")[0] in self.selected_tissues): continue 

            G.add_node(Edge_df.index[i], celltype= Edge_df.index[i].split("_")[1], tissue= Edge_df.index[i].split("_")[0],
                                        n_genes= Node_df.loc[Node_df["name"]==Edge_df.index[i], "gene_count"].values[0])
            for j in range(i+1, 28):
                if not ((self.selected_cell_types == None) or (self.selected_cell_types==[])): 
                    if not (Edge_df.columns[j].split("_")[1] in self.selected_cell_types): continue
                
                if not ((self.selected_tissues == None) or (self.selected_tissues==[])):
                    if not (Edge_df.columns[j].split("_")[0] in self.selected_tissues): continue 


                i_n = Node_df.loc[Node_df["name"]==Edge_df.index[i], "gene_count"].values[0]
                j_n = Node_df.loc[Node_df["name"]==Edge_df.columns[j], "gene_count"].values[0]
                IoU = Edge_df.iloc[i,j] / (i_n+j_n - Edge_df.iloc[i,j])
                if IoU<self.graph_threshold: continue
                G.add_edge(Edge_df.index[i], Edge_df.columns[j], common_genes=Edge_df.iloc[i,j], IoU=IoU)


        if self.color_by =="cell_type":
            cmap = self.cdict[self.color_by]
            dim = "celltype"
        else: 
            cmap = self.cdict["tissue"]
            dim = "tissue"

        graph = hv.Graph.from_networkx(G, nx.layout.fruchterman_reingold_layout, k=1)\
            .opts(edge_line_width=hv.dim("IoU")*15, 
                  edge_line_color=hv.dim("IoU"),
                  node_radius=np.sqrt(hv.dim("n_genes")/1000000/np.pi),
                  edge_cmap="Grey_r", colorbar=True,
                  node_color=hv.dim(dim).categorize(cmap, default='#999999'),
                  inspection_policy="edges",
                  responsive=True, max_height=450, min_height=250,
                  show_legend=True, legend_position='bottom',
                  xlim=(-1.1, 1.1), ylim=(-1.1, 1.1), shared_axes=False, xaxis=None, yaxis=None)
        return graph


    @param.depends("selected_combo_1", "selected_combo_2", "color_by")
    def venn_diagram(self):
        import matplotlib.pyplot as plt
        from matplotlib_venn import venn2
        from matplotlib_venn.layout.venn2 import DefaultLayoutAlgorithm
        import matplotlib
        matplotlib.use('agg')

        
        Node_df = self.graph_data["nodes"]
        first_count = Node_df[Node_df["name"]==self.selected_combo_1]["gene_count"].values[0]

        fig, ax = plt.subplots(figsize=(5,5))

        #print(self.selected_combo_1, self.selected_combo_2)
        if self.selected_combo_1==None or self.selected_combo_2==None or self.selected_combo_1==self.selected_combo_2:
            return "please select models to compare!"

        Edge_df = self.graph_data["edges"]
        second_count = Node_df[Node_df["name"]==self.selected_combo_2]["gene_count"].values[0]
        intersection = Edge_df.loc[self.selected_combo_1, self.selected_combo_2]
        #print(first_count, second_count, intersection)

        if self.color_by=="cell_type":
            col_A = self.cdict["cell_type"][self.selected_combo_1.split("_")[1]]
            col_B = self.cdict["cell_type"][self.selected_combo_2.split("_")[1]]
        else: # color by tissue
            col_A = self.cdict["tissue"][self.selected_combo_1.split("_")[0]]
            col_B = self.cdict["tissue"][self.selected_combo_2.split("_")[0]]
        
        ax = venn2(subsets=(first_count, second_count, intersection), 
                 set_labels=(self.selected_combo_1, self.selected_combo_2),
                 set_colors=("blue", "red"), alpha=0.7,
                 layout_algorithm=DefaultLayoutAlgorithm(fixed_subset_sizes=(first_count,second_count,intersection)))

        plt.close(fig)

        return pn.pane.Matplotlib(fig, dpi=80, tight=True)


    @pn.depends("selected_combo_1", "selected_combo_2", "color_by")
    def pathway_bars(self):
        data = self.pathways
        if self.selected_combo_1==None or self.selected_combo_2==None or self.selected_combo_1==self.selected_combo_2:
            return "please select models to compare!"
        
        freqs = (data.loc[:, [self.selected_combo_1, self.selected_combo_2]].drop("total_genes", axis=0)\
                 .sort_values(by=self.selected_combo_1, ascending=False).stack()).reset_index()\
                 .rename({"level_0": "pathway", "level_1": "model", 0: "frequency"}, axis=1)
        freqs.pathway = freqs.pathway.apply(lambda x: x.replace("HALLMARK_", ""))

        #print(freqs.head(16))
        bars = hv.Bars(freqs.head(16), kdims=["pathway", "model"]).opts(
            multi_level=False, #invert_axes=True,
            responsive=True, min_width=500, min_height=400,
            xrotation=35,
            legend_position="top"
        )

        return bars
        




#########################################
m=20
test = scRNAViewer()
sidebar = pn.ui.Column(pn.Param(test.param, show_name=False,
                   widgets={
    'color_by': {"widget_type": pn.ui.Pill, "size": "small",
                 "description": "variable to color plots by"},
    'selected_tissues': {"widget_type": pn.ui.MultiPill, "size": "small",
                            "description": "select tissues to filter by"},
    'selected_cell_types': {"widget_type": pn.ui.MultiPill, "size": "small",
                            "description": "select cell types to filter by"},
    'age_range': {"widget_type": pn.ui.IntRangeSlider, "size": "small",
                  "description": "select age range to display"}},
                  parameters = ["color_by", "selected_tissues", "selected_cell_types", "age_range"]
    ),
    test.age_hist)

UMAP_and_bars = pn.ui.Column(pn.ui.Row(test.UMAP_plot, pn.ui.Tabs(("by cell", test.cell_bars),
                                       ("by donor", test.donor_bars))))


LASSO_eval = pn.ui.Column(pn.Param(test.param, show_name=False,
                widgets={'lasso_by': {"widget_type": pn.ui.Pill, "size": "small", 
                                      "description": "separate into plots by this variable, none for all predictions in the same plot", 
                                      "name": "separate by"}},
                parameters = ["lasso_by"]),
    test.lasso_plots, test.lasso_table, margin=m, sizing_mode="stretch_both", min_height=500)



gene_explorer = pn.ui.Column(pn.Param(test.param, show_name=False,
                                      widgets={"graph_threshold": {"widget_type": pn.ui.FloatSlider, "size": "small",
                                                                   "description": "select lower similarity (IoU) threshold for displaying graph edges"}},
                                        parameters = ["graph_threshold"]),
    test.model_graph, 
    pn.Param(test.param, show_name=False,
             widgets={"selected_combo_1": {"widget_type": pn.ui.Select, "size": "small",
                                           "description": "select first model for comparison"},
                      "selected_combo_2": {"widget_type": pn.ui.Select, "size": "small",
                                           "description": "select second model for comparison"}},
             parameters = ["selected_combo_1", "selected_combo_2"], default_layout=pn.Row),
             pn.ui.Row(test.venn_diagram, test.pathway_bars, sizing_mode="stretch_both"), margin=m, sizing_mode="stretch_both")





layout = pn.ui.Row(sidebar, pn.ui.Tabs(("Overview", UMAP_and_bars),
                                       ("Lasso eval", LASSO_eval),
                                       ("Gene Explorer", gene_explorer)))

page = pn.ui.Page(
    main = [layout],
    sidebar = [sidebar]
)

if pn.state.served:
    layout.servable()
