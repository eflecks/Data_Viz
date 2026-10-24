import pandas as pd
import numpy as np
import panel as pn


from bokeh.models import ColumnDataSource
from bokeh.palettes import Bright6
from bokeh.plotting import figure
from bokeh.transform import factor_cmap

# load data
@pn.cache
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




input_var = pn.ui.Select(
    label="input_var",
    value="cell_type",
    options=["cell_type", "tissue"],
    description="which variable to color by",
)


source_data = get_UMAP_data()
VAR = list(source_data[input_var].unique())