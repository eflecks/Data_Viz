import numpy as np
import pandas as pd
import panel  as pn

import hvplot.pandas
from holoviews import dim, opts


@pn.cache # only read data once
def get_UMAP_data():
    df = pd.read_csv("data/raw_umap.csv")
    return df





