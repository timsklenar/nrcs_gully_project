#%%
import numpy
import pprint
import os
from os.path import join as opj
import pandas as pd
import traceback as tb
# from pandas import MultiIndex as mi
# from tqdm import tqdm
import time
import multiprocessing as mp
# import math
# import sys
# sys.path.insert(0, os.path.abspath(r"C:\git_repos\tsklenar\dep_utilities"))
# # import tim_utils
# from tim_utils import read_a_pickle,write_list_pickle,write_dict_pickle
#%%
import pickle
# import matplotlib.pyplot as plt
# import statsmodels.api as sm 
# from statsmodels.formula.api import ols
# import patsy 
# from patsy import dmatrices
# from statsmodels.graphics.api import abline_plot  
#%%
def write_list_pickle(a_list,file_path):
    assert isinstance(a_list, list), "not a list"
    assert isinstance(file_path,str), "file path not a string"
    
    # store list in binary file so 'wb' mode
    with open(file_path, 'wb') as fp:
        pickle.dump(a_list, fp)
        # print('Done writing list into a binary file')


def write_dict_pickle(a_dict,file_path):
    assert isinstance(a_dict, dict), "not a dictionary"
    assert isinstance(file_path,str), "file path not a string"
    # store list in binary file so 'wb' mode
    with open(file_path, 'wb') as fp:
        pickle.dump(a_dict, fp)
        # print(f'Done writing dictionary into a binary file at: {file_path}')

def read_a_pickle(file_path):
    assert isinstance(file_path,str)
    # for reading also binary mode is important
    with open(file_path, 'rb') as fp:
        n_list = pickle.load(fp)
        return n_list

#%%
# cpus_to_use=os.cpu_count()
    # full_results_df=pd.read_pickle(r'E:\DEP_nrcs_gully_test6\gap_distance_results\cleaned_full_data_subset_for_stats.pkl')
# resolutions=[3]#,2,1]
# snaps=[3]#,6,9]
groupings=["huc_12","mlra_id","state","full_domain"]#,"state","mlra_id"]#
ti_list=["sca","spi","mod_spi","gord","gord_change"]#"spi","mod_spi","gord","gord_change"]#,"cti"]#["mod_spi"]#["sca","spi"]#["sca","spi","mod_spi","cti"]
# combinations=[[res,snp,group,ti_name] for res in resolutions for snp in snaps for group in groupings for ti_name in ti_list]

results_list=[]
for geographic_scale in groupings:
    print(f"working on {geographic_scale}")
    dir_path=f"E:\\DEP_nrcs_gully_test6\\leave_one_out\\{geographic_scale}"
    for root_dir,directories,file_paths in os.walk(dir_path):
        for file_path in file_paths:
            if "_dict.pkl" in file_path:
                temp_split=file_path.split("_fcid_")
                # print(len(temp_split))
                ti_name=temp_split[0]
                temp_dict=read_a_pickle(os.path.join(root_dir,file_path))
                temp_dict["ti_name"]=ti_name
                temp_dict["calibration_scale"]=geographic_scale
                results_list.append(temp_dict)
    print(f"finished with {geographic_scale}")
print(len(results_list))
results_df=pd.DataFrame(results_list)

# results_df
results_df["res"]=results_df.apply(lambda row: int(row.full_gully_id[-2]), axis=1)
results_df["snap_dist"]=results_df.apply(lambda row: int(row.full_gully_id[-1]), axis=1)
results_df["huc_12"]=results_df.apply(lambda row: row.full_gully_id[:12], axis=1)
results_df["unique_id"]=results_df.apply(lambda row: row.full_gully_id[12:-2], axis=1)
results_df["huc_12"]=results_df["huc_12"].astype("category")
results_df["unique_id"]=results_df["unique_id"].astype("category")
results_df["full_gully_id"]=results_df["full_gully_id"].astype("category")
results_df["ti_name"]=results_df["ti_name"].astype("category")
results_df["calibration_scale"]=results_df["calibration_scale"].astype("category")


results_df["sqr_error"]=results_df.error*results_df.error
results_df.to_pickle(r"E:\DEP_nrcs_gully_test6\leave_one_out\leave_one_out_results_df.pkl")
results_df.to_csv(r"E:\DEP_nrcs_gully_test6\leave_one_out\leave_one_out_results_df.csv")
# pd.to_pickle(results_df,r"E:\DEP_nrcs_gully_test6\leave_one_out\leave_one_out_results_df.pkl")
# pd.to_csv(results_df,r"E:\DEP_nrcs_gully_test6\leave_one_out\leave_one_out_results_df.csv")
# results_df.rename(columns={"full_"})
# for roots,directories,file_paths in os.walk(r"E:\DEP_nrcs_gully_test6\leave_one_out\huc_12"):
#     for index,file_path in enumerate(file_paths):
#         if index < 10 and "_df.pkl" in file_path:
#             print(file_path)
            
# #%%
# for res,snap,group,ti_name in combinations:
#         # for current_group in groupings:
    