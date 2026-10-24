from pathlib import Path

import numpy as np
from shiny.express import input, ui
from shiny import render

#from shiny import *
from shinywidgets import *
from shinywidgets import render_bokeh, render_widget

with ui.nav_panel("Overview"):
    ui.input_selectize(
        "color_var",
        "select variable",
        choices=["sex", "tissue", "cell_type"]
    )
    
    
    @render_bokeh
    def _():
        import pandas as pd
        from bokeh.models import ColumnDataSource
        from bokeh.palettes import Bright6
        from bokeh.plotting import figure
        from bokeh.transform import factor_cmap
        
        
            
        df = pd.read_csv("/home/ellen/Documents/WiSe2627/PiB/Scripts/umap_data.csv")
        df=df.sample(25000)
        VAR = sorted(df[input.color_var()].unique())
        source = ColumnDataSource(df)

            
        p = figure(x_axis_label="Umap 1", y_axis_label="Umap 2", 
                   tools=["hover", "wheel_zoom", "pan", "reset"])

        for category, color in zip(VAR, Bright6):
            data = df[df[input.color_var()]==category]
            p.scatter(data["Umap_X"], data["Umap_Y"], 
                  muted_color=color, muted_alpha=0, alpha=1, color=color,
                  legend_label=category, size=0.75)
        
        
        p.legend.location = "left"
        p.legend.click_policy="mute"

        return p
    

with ui.nav_panel("Page 2"):
    "Page 2 content"





