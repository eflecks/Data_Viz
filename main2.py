import numpy as np
import pandas as pd
import panel  as pn
import param

import hvplot.pandas
import holoviews as hv
from holoviews import dim, opts

hv.extension("bokeh")
pn.extension()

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
CELLDIM = hv.dim("cell_type").categorize(COLORDICT, default='#999999')
TISSUEDIM = hv.dim("tissue").categorize(COLORDICT, default='#999999')
SEXDIM = hv.dim("sex").categorize({"male": "#377eb8", "female": "#f781bf"}, default = '#999999')
AGEDIM = hv.dim("age")


@pn.cache # only read data once
def get_UMAP_data():
    """read umap data from csv file"""
    df = pd.read_csv("data/raw_umap.csv")
    return df





class scRNAViewer(param.Parameterized):
    UMAP_data = get_UMAP_data()
    color_by = param.Selector(default="tissue", 
                              objects=["cell_type", "tissue", "sex", 
                                       "sample_type", "study"]) # age doesn't really work (non-categorical)
    selected_cell_types = param.ListSelector(objects=["TCD4", "TCD8", "B cell", 
                                                      "mononuclear phagocyte"])
    selected_tissues = param.ListSelector(objects=["lung", "blood", "breast", 
                                                   "uvea", "ovary", "colorectum", 
                                                   "liver", "skin epidermis"])



    
    @param.depends("selected_cell_types", "selected_tissues", "color_by")
    def distribution_bars(self, plot_var, by):
        if self.color_by=="age":
            cmap = "viridis"
        else:
            cmap = COLORDICT
        #plot_var, by = "cell_type", "donor"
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
                      "cmap":           cmap,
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
        data = self.UMAP_data
        # get data group counts (grouped by: tissue or cell_type and color_var)
        if (self.selected_cell_types != None):
            data = data.filter(cond=data.cell_type.isin(self.selected_cell_types))
        if (self.selected_tissues != None):
            data = data.filter(cond=data.tissue.isin(self.selected_tissues))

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
            
        return bars

    def cell_bars(self):
        by_cell = pn.Column(self.distribution_bars(plot_var="cell_type", by="cell"),
                         self.distribution_bars(plot_var="tissue", by="cell"))
        return by_cell

    def donor_bars(self):
        by_donor = pn.Column(self.distribution_bars(plot_var="cell_type", by="donor"),
                          self.distribution_bars(plot_var="tissue", by="donor"))
        return by_donor


    @param.depends("selected_cell_types", "selected_tissues", "color_by")
    def UMAP_plot(self):
        """plot UMAP colored by color_var"""
        data = self.UMAP_data

        if (self.selected_cell_types != None):
            data = data.filter(cond=data.cell_type.isin(self.selected_cell_types))
        if (self.selected_tissues != None):
            data = data.filter(cond=data.tissue.isin(self.selected_tissues))
        
        colors = [COLORDICT[x] for x in data[self.color_by].unique()]
        overlay = data.hvplot("Umap_1", "Umap_2", by=self.color_by, kind="scatter", 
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



#########################################

test = scRNAViewer()
row = pn.ui.Row(test.param, test.UMAP_plot, pn.ui.Tabs(("by cell", test.cell_bars),
                                       ("by donor", test.donor_bars)))

if pn.state.served:
    row.servable()