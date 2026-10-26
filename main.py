from bokeh.layouts import column, row
from bokeh.models import (
    ColumnDataSource,
    Div,
    FactorRange,
    HoverTool,
    Range1d,
    Select,
    TapTool,
    Title,
)
from bokeh.plotting import figure
import panel as pn
import numpy as np
import pandas as pd


@pn.cache # only read data once
def get_UMAP_data():
    df = pd.read_csv("/home/ellen/Documents/WiSe2627/PiB/Scripts/umap_data.csv")
    df=df.sample(25000)
    return df

def make_UMAP_plot(df, VAR, input_var):
    p = figure(x_axis_label="Umap 1", y_axis_label="Umap 2", 
                       tools=["hover", "wheel_zoom", "pan", "reset"])
    
    for category, color in zip(VAR, Bright6):
        data = df[df[input_var]==category]
        p.scatter(data["Umap_X"], data["Umap_Y"], 
                    muted_color=color, muted_alpha=0, alpha=1, color=color,
                    legend_label=category, size=0.75)
            
            
    p.legend.location = "left"
    p.legend.click_policy="mute"



df = get_UMAP_data()



var = Select(
        title="State or territory",
        value="WA",
        options=[
            (code, f"{name} ({code})")
            for code, name in sorted(STATE_NAMES.items(), key=lambda item: item[1])
        ],
    )

p = make_UMAP_plot(df, )

bokeh_pane = pn.pane.Bokeh(p, theme="dark_minimal")



dataset_tab = pn.ui.Grid(
    bokeh_pane,
    container=True, spacing=1, margin=10
)

pn.ui.Tabs(
    ('Dataset', dataset_tab),
    ('Gene Viewer', genes_tab),
    ('Regression', regression_pane),
    dynamic=True, sizing_mode='stretch_both'
).servable()