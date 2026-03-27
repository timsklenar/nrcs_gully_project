import arcpy
import numpy
import pprint
import math
import os
from os.path import join as opj
import pandas as pd
from pandas import MultiIndex as mi
import multiprocessing as mp
import datetime
import sys
sys.path.append(r"C:\git_repos\tsklenar\dep_utilities")
import tim_utils
from tim_utils import read_a_pickle,write_dict_pickle,write_list_pickle
from tqdm import tqdm
#%%
xl_path=r"E:\DEP_nrcs_gully_test6\hucs_w_st_mlra.xlsx"
xl_df=pd.read_excel(xl_path)
xl_df=pd.read_excel(io=xl_path,dtype={"HUC12":"category","STATE_ABBR":"category","MLRA_ID":"category"})#,"MLRARSYM":"category","MLRA_NAME":"category"
join_df=xl_df[["HUC12","STATE_ABBR","MLRA_ID"]]
join_df.rename(columns={"HUC12":'huc_12',"STATE_ABBR":"state","MLRA_ID":"mlra_id"},inplace=True)
print(join_df)
leave_one_out_df=pd.read_pickle(r"e:\DEP_nrcs_gully_test6\leave_one_out\leave_one_out_results_df.pkl")
hucs_subset=leave_one_out_df.huc_12.unique()
print(hucs_subset)
join_subset=join_df[join_df["huc_12"].isin(hucs_subset)]
print(join_subset)
full_df=leave_one_out_df.merge(join_subset,on=['huc_12'])#pd.merge(full_df,join_subset,"outer")
print(full_df)
full_df.to_pickle(r"e:\DEP_nrcs_gully_test6\leave_one_out\leave_one_out_results_df_appended_st_mlra.pkl")
# full_df.to_pickle(r"E:\DEP_nrcs_gully_test6\gap_distance_results\cleaned_full_results_with_st_mlra.pkl")