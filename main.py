import numpy as np
import pandas as pd
import panel  as pn

import hvplot.pandas
import holoviews as hv
from holoviews import dim, opts

hv.extension("bokeh")
pn.extension()

class PiB_viewer(pn.viewable.Viewer):
    def __init__(self, **params):
        super().__init__(**params)



@pn.cache # only read data once
def get_UMAP_data():
    df = pd.read_csv("data/raw_umap.csv")
    return df

def define_colors(color_var):
    match color_var:
    # from bokeh.palettes import Set1
        case "tissue":
            # there are 8 tissues
            color_dict = {"lung":  '#ffff33',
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

    return color_dict



