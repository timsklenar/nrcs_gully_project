#%%
import numpy
import pprint
import os
from os.path import join as opj
import pandas as pd
# from pandas import MultiIndex as mi
# from tqdm import tqdm
# import time
# import multiprocessing as mp
# import math
import sys
sys.path.insert(0, os.path.abspath(r"C:\git_repos\tsklenar\dep_utilities"))
# import tim_utils
from tim_utils import read_a_pickle,write_list_pickle,write_dict_pickle
#%%
import matplotlib.pyplot as plt
import statsmodels.api as sm 
from statsmodels.formula.api import ols
import patsy 
from patsy import dmatrices
from statsmodels.graphics.api import abline_plot  
#%%
full_results_df=pd.read_pickle(r'E:\DEP_nrcs_gully_test6\gap_distance_results\cleaned_full_data_subset_for_stats.pkl')


# def ti_type_slicer(full_df,ti):
#     sliced_df=full_df[["res","snap_dist","state","mlra_id","huc_12","flow_id","x_value","y_value","rel_len",f"{ti}"]]
#     return(sliced_df)
def ti_threshold_slicer(full_df,ti,threshold_value,factors_list=None):
    
    if "unique_id" not in full_df.columns:
        full_df["unique_id"]=full_df.huc_12.astype("string")+full_df.flow_id.astype("string")
    
    sliced_df=full_df[["full_combo_id","res","snap_dist","state","mlra_id","huc_12","flow_id","unique_id","x_value","y_value","rel_len",f"{ti}"]]
    
    # temp_df=sliced_df[["res","snap_dist","unique_id",f"{ti}"]]
    
    temp_df=sliced_df[["full_combo_id",f"{ti}"]]

    temp_df = temp_df[temp_df[f"{ti}"]<=threshold_value]
    
    # max_values_df=temp_df.groupby(["res","snap_dist","unique_id"],observed=False).max()

    max_values_df=temp_df.groupby(["full_combo_id"],observed=False).max()

    max_values_df=max_values_df.rename(columns={f"{ti}": f"{ti}_max"})
    
    max_values_df=max_values_df.reset_index()
    # print(max_values_df.head())
    # merged_df=sliced_df.merge(max_values_df, on=["res","snap_dist","unique_id"])

    merged_df=sliced_df.merge(max_values_df, on=["full_combo_id"])
    # print(merged_df.head())
    threshold_df=merged_df[merged_df[f"{ti}"]==merged_df[f"{ti}_max"]]
    
    if factors_list is not None:
        full_list=factors_list+["full_combo_id","res","snap_dist","huc_12","flow_id","x_value","y_value","rel_len",f"{ti}"]
        threshold_df=threshold_df[full_list]
    return(threshold_df)

#%%


#BLOCK TO CALCULATE OVERALL STATS
groupings_list=['state','mlra_id','huc_12']
terrain_index_list=["sca_ln","spi_ln","mod_spi_ln","shifted_cti_ln","gord"]#["gord"]#
log_name_dict={"sca_ln":"sca","spi_ln":"spi","mod_spi_ln":"mod_spi","shifted_cti_ln":"cti","gord":"gord"}
stats_path=f"E:\\DEP_nrcs_gully_test6\\gap_distance_results\\stats_results\\stats_dfs"

res_list=[1,2,3]
snap_list=[3,6,9]

results_dict={}
fractional_values_list=numpy.linspace(-2,2,num=101)
for current_terrain_index in terrain_index_list:
    results_dict[current_terrain_index]={}
    for current_res in res_list:
        results_dict[current_terrain_index][current_res]={}
        for current_dist in snap_list:
            print(f"Processing {log_name_dict[current_terrain_index]} at\nresolution {current_res} and snap distance {current_dist}")
            # results_dict[current_terrain_index][current_res][current_dist]={}
            stats_df=pd.read_pickle(os.path.join(stats_path,f"stats_{current_terrain_index}_{current_res}r_{current_dist}s_state.pkl"))
            starting_value=stats_df["overall_mean"].values[0]
            current_std=stats_df["overall_std"].values[0]
            # print(starting_value)
            # print(current_std)
            if "ln" in current_terrain_index:
                bottom_val=starting_value-2*current_std
                top_val=starting_value+2*current_std
                exp_values_list=numpy.linspace(bottom_val,top_val,num=101)
                test_values_list=[numpy.e**x for x in exp_values_list]
            else:
                bottom_val=starting_value-2*current_std
                top_val=starting_value+2*current_std
                test_values_list=numpy.linspace(bottom_val,top_val,num=101)
            current_working_df=full_results_df[(full_results_df.res==current_res)&(full_results_df.snap_dist==current_dist)]
            current_rel_len_results=[]
            for index_num,current_thresh_val in enumerate(test_values_list):    
                current_slice=ti_threshold_slicer(current_working_df,log_name_dict[current_terrain_index],current_thresh_val)
                # print(current_slice['rel_len'].mean())
                current_stats_list=[fractional_values_list[index_num],current_thresh_val,
                                    current_slice['rel_len'].min(),current_slice['rel_len'].mean(),
                                    current_slice['rel_len'].median(),current_slice['rel_len'].max(),
                                    len(current_slice['rel_len']),current_slice['rel_len'].std()]
                current_rel_len_results.append(current_stats_list)
            results_dict[current_terrain_index][current_res][current_dist]=current_rel_len_results
            
            # current_ti_slice=ti_threshold_slicer(test_df,current_terrain_index,starting_value)                       
            # print(current_ti_slice.mean())
print(results_dict)
write_dict_pickle(results_dict,f"E:\\DEP_nrcs_gully_test6\\gap_distance_results\\relative_length_results\\results_dict_by_ti_res_snap.pkl")
# write_dict_pickle(results_dict,f"E:\\DEP_nrcs_gully_test6\\gap_distance_results\\relative_length_results\\gord_results_dict_by_ti_res_snap.pkl")


##BLOCK TO CALCULATE STATS BY SUBGROUP (STATE, MLRA, HUC12)
groupings_list=['state','mlra_id','huc_12']#['huc_12']#['state']#['mlra_id']#
terrain_index_list=["sca_ln","spi_ln","mod_spi_ln","shifted_cti_ln","gord"]
log_name_dict={"sca_ln":"sca","spi_ln":"spi","mod_spi_ln":"mod_spi","shifted_cti_ln":"cti","gord":"gord"}
stats_path=f"E:\\DEP_nrcs_gully_test6\\gap_distance_results\\stats_results\\stats_dfs"

res_list=[1,2,3]
snap_list=[3,6,9]

results_dict={}
fractional_values_list=numpy.linspace(-2,2,num=101)
print(fractional_values_list)
for current_terrain_index in terrain_index_list:
    results_dict[current_terrain_index]={}
    for current_res in res_list:
        results_dict[current_terrain_index][current_res]={}
        for current_dist in snap_list:
            
            results_dict[current_terrain_index][current_res][current_dist]={}
            for current_group in groupings_list:
                print(f"Processing {log_name_dict[current_terrain_index]} at resolution {current_res},\nsnap distance {current_dist} and {current_group} grouping")
                results_dict[current_terrain_index][current_res][current_dist][current_group]={}
                stats_df=pd.read_pickle(os.path.join(stats_path,f"stats_{current_terrain_index}_{current_res}r_{current_dist}s_{current_group}.pkl"))
                group_levels_list=list(stats_df.index)
                for current_level in group_levels_list:
                    print(f"current level: {current_level}")
                    # mean_values=stats_df[[f"{current_group}","mean"]]
                    current_mean=stats_df.loc[current_level,"mean"]
                    current_std=stats_df.loc[current_level,"std"]
                    # print(starting_value)
                    # print(current_std)
                    if "ln" in current_terrain_index:
                        bottom_val=starting_value-2*current_std
                        top_val=starting_value+2*current_std
                        exp_values_list=numpy.linspace(bottom_val,top_val,num=101)
                        test_values_list=[numpy.e**x for x in exp_values_list]
                    else:
                        bottom_val=current_mean-2*current_std
                        top_val=current_mean+2*current_std
                    test_values_list=numpy.linspace(bottom_val,top_val,num=101)
                    current_working_df=full_results_df[(full_results_df.res==current_res)
                                                       &(full_results_df.snap_dist==current_dist)
                                                       &(full_results_df[f"{current_group}"]==current_level)]
                    current_rel_len_results=[]
                    for index_num,current_thresh_val in enumerate(test_values_list):    
                        current_slice=ti_threshold_slicer(current_working_df,log_name_dict[current_terrain_index],
                                                          current_thresh_val,factors_list=[f"{current_group}"])
                        # print(current_slice['rel_len'].mean())
                        # print(current_slice)
                        # print(current_slice.shape)
                        # print(len(current_slice["rel_len"]))

                        current_stats_list=[fractional_values_list[index_num],current_thresh_val,
                                            current_slice['rel_len'].min(),current_slice['rel_len'].mean(),
                                            current_slice['rel_len'].median(),current_slice['rel_len'].max(),
                                            len(current_slice['rel_len']),current_slice['rel_len'].std()]
                        current_rel_len_results.append(current_stats_list)
                    results_dict[current_terrain_index][current_res][current_dist][current_group][current_level]=current_rel_len_results
                    
            # current_ti_slice=ti_threshold_slicer(test_df,current_terrain_index,starting_value)                       
            # print(current_ti_slice.mean())
print(results_dict)
write_dict_pickle(results_dict,f"E:\\DEP_nrcs_gully_test6\\gap_distance_results\\relative_length_results\\results_dict_by_ti_res_snap_group_levels.pkl")
# write_dict_pickle(results_dict,f"E:\\DEP_nrcs_gully_test6\\gap_distance_results\\relative_length_results\\gord_results_dict_by_ti_res_snap_group_levels.pkl")

# for current_terrain_index in terrain_index_list:
#     res_list=[1,2,3]
#     snap_list=[3,6,9]
#     for current_res in res_list:
#         for current_dist in snap_list:
#             for current_group in groupings_list:
                
#                 stats_df=pd.read_pickle(os.path.join(stats_path,f"stats_{current_terrain_index}_{current_res}r_{current_dist}s_{current_group}.pkl"))
#                 # stats_df=stats_df.reset_index()
#                 print(stats_df)
#                 for current_group_level in stats_df.index:
#                     print(current_group_level)
#                     starting_value=stats_df.loc[[current_group_level], ["mean"]].values[0][0]
#                     current_std=stats_df.loc[[current_group_level], ["std"]].values[0][0]
#                     print(starting_value)

#                 # for current_group_item in stats_df[f"{current_group}"]:
#                 #     starting_value=stats_df[]
# %%
