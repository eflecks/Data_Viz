import numpy as np
import pandas as pd
import panel  as pn
import param

import hvplot.pandas
import holoviews as hv
from holoviews import dim, opts

hv.extension("bokeh")
pn.extension()



@pn.cache # only read data once
def get_UMAP_data():
    """read umap data from csv file"""
    df = pd.read_csv("data/raw_umap.csv")
    return df





class scRNAViewer(param.Parameterized):
    UMAP_data = get_UMAP_data()
    color_by = param.Selector(default="tissue", 
                              objects=["cell_type", "tissue", "sex", 
                                       "disease", "study", "age"])
    selected_cell_types = param.ListSelector(objects=["TCD4", "TCD8", "B cell", 
                                                      "mononuclear phagocyte"])
    selected_tissues = param.ListSelector(objects=["lung", "blood", "breast", 
                                                   "uvea", "ovary", "colorectum", 
                                                   "liver", "skin epidermis"])



    
    @param.depends("selected_cell_types", "selected_tissues", "color_by", watch=True)
    def distribution_bars(self, plot_var, by):
        print(self.selected_tissues)
        data = self.UMAP_data
        # get data group counts (grouped by: tissue or cell_type and color_var)
        if (self.selected_cell_types != None):
            data = data.filter(cond=data.tissue.isin(self.selected_tissues))
        if (self.selected_tissues != None):
            data = data.filter(cond=data.cell_type.isin(self.selected_cell_types))
            
        gr = data.groupby([plot_var, self.color_by])["donor_id"]
        if by=="donor": df = gr.unique()
        if by=="cell": df = gr.count()

        # make bar chart
        if plot_var==self.color_by:
            # no stacking or grouping
            match by:
                case "cell":
                    bars = hv.Bars(data.groupby([plot_var])["donor_id"].count(), kdims=[plot_var])
                case "donor":
                    bars = hv.Bars(data.groupby([plot_var])["donor_id"].nunique(), kdims=[plot_var])
            bars.opts(color=self.color_by, hover_tooltips=[(f"{by}s", f"@donor_id")])#, **kwargs)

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
                                              (f"{by}s", f"@donor_id")])#, **kwargs)
            
        return bars


df = get_UMAP_data()

test = scRNAViewer()
row = pn.ui.Row(test.param, test.distribution_bars("cell_type", "donor"))

if pn.state.served:
    row.servable()