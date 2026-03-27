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

def ti_threshold_slicer(full_df,ti,threshold_value,factors_list=None):
    
    if "unique_id" not in full_df.columns:
        full_df["unique_id"]=full_df.huc_12.astype("string")+full_df.flow_id.astype("string")
    
    sliced_df=full_df[["full_combo_id","res","snap_dist","state","mlra_id","huc_12","flow_id","unique_id","x_value","y_value","rel_len",f"{ti}"]]
    del(full_df)
    # temp_df=sliced_df[["res","snap_dist","unique_id",f"{ti}"]]
    
    temp_df=sliced_df[["full_combo_id",f"{ti}"]]

    temp_df = temp_df[temp_df[f"{ti}"]<=threshold_value]
    
    # max_values_df=temp_df.groupby(["res","snap_dist","unique_id"],observed=False).max()

    max_values_df=temp_df.groupby(["full_combo_id"],observed=True).max()
    del(temp_df)
    max_values_df=max_values_df.rename(columns={f"{ti}": f"{ti}_max"})
    
    max_values_df=max_values_df.reset_index()
    # print(max_values_df.head())
    # merged_df=sliced_df.merge(max_values_df, on=["res","snap_dist","unique_id"])

    merged_df=sliced_df.merge(max_values_df, on=["full_combo_id"])
    # print(merged_df.head())
    del(sliced_df,max_values_df)
    threshold_df=merged_df[merged_df[f"{ti}"]==merged_df[f"{ti}_max"]]
    
    if factors_list is not None:
        full_list=factors_list+["full_combo_id","res","snap_dist","huc_12","flow_id","x_value","y_value","rel_len",f"{ti}"]
        threshold_df=threshold_df[full_list]
    return(threshold_df)

"""Calculate initial value relative length value based on an initial threshold value
Increment threshold some starting step value, calculate new relative length.
If the absolute value or square of the relative length improved we got closer to the best solution, 
so we need to go farther.  If it got worse we need to go the other direction. 
Keep going until the solution goes from better to worse, then reverse direction between the last two values 
with incrementally smaller steps between until some value near zero relative length is found 
or some iteration limit is hit"""


def leave_one_out(group_df: pd.DataFrame,ti_name:str, grouping_column_name:str,current_grouping_value,
                  max_iterations:int=100,group_factor:str=None):
    
    gord_change_flag=False

    if ti_name=="gord_change":
        group_df=group_df[group_df.gord_change==1]
        ti_name="gord"
        gord_change_flag=True
    
    """take out a gullyhead, """
    working_group_df=group_df[group_df[grouping_column_name]!=current_grouping_value]
    left_out_gully_df=group_df[group_df[grouping_column_name]==current_grouping_value]
    del(group_df)
    
    iteration_counter=0
    # gully_head_flag=False
    upperbound=working_group_df[ti_name].max()
    lowerbound=working_group_df[ti_name].min()
    # current_tolerance=100000.0

    if group_factor is not None:
        group_factor=[group_factor]


    """This loops over the current domain to find the terrain index value that gives a mean relative length
    as close to 0 as possible (eg the TI value at the gully heads)"""
    min_change_flag=True
    max_change_flag=True
    
    while (min_change_flag==True or max_change_flag==True) and (iteration_counter < max_iterations):
        
        """Save the TI values to check against later"""
        current_min=lowerbound
        current_max=upperbound
        
        iteration_counter+=1
        # print(f"iteration: {iteration_counter}, upperbound: {upperbound}, lowerbound: {lowerbound}")# previous tolerance: {current_tolerance}")
        
        """Make a list of test values, starting with the min and max threshold values in the 
        given dataset and then getting iteratively closer to the gullyhead"""
        
        threshold_values_list=numpy.linspace(lowerbound,upperbound,num=10)
        # print(threshold_values_list)
        if ti_name in ["gord","gord_change"]:
            temp_up_list=[numpy.ceil(x) for x in threshold_values_list]
            temp_down_list=[numpy.floor(x) for x in threshold_values_list]
            temp_list=temp_up_list+temp_down_list
            threshold_values_list=list(set(temp_list))
            # print(threshold_values_list)
        rel_len_list=[]

        for threshold_value in threshold_values_list:
            current_slice=ti_threshold_slicer(working_group_df,ti_name,threshold_value,
                                              factors_list=group_factor)
            
            current_rel_len=current_slice["rel_len"].mean()
            del(current_slice)
            rel_len_list.append(current_rel_len)

        
        """Collate ti vals and relative length vals into a df and find the ones closest to the gullyhead,
        setting the new upper and lower boundaries of observation"""
        
        # ten_sample_list=list(zip())
        ten_sample_df=pd.DataFrame(zip(threshold_values_list,rel_len_list),columns=["ti_value","mean_rel_len"])
        
        pos_len=ten_sample_df[ten_sample_df.mean_rel_len>=0]
        neg_len=ten_sample_df[ten_sample_df.mean_rel_len<0]

        new_low_ti=pos_len.loc[pos_len.mean_rel_len==pos_len["mean_rel_len"].min(),"ti_value"].squeeze().max()
        new_high_ti=neg_len.loc[neg_len.mean_rel_len==neg_len["mean_rel_len"].max(),"ti_value"].squeeze().min()
        # if new_high_ti < new_low_ti:

        """Lowerbound TI should always be lower, but because the data isn't totally 
        continuous the domain can flip and break the logic.  These while loops should prevent that"""

        while new_high_ti < new_low_ti:
            neg_len=neg_len.drop(neg_len[neg_len["ti_value"]==new_high_ti].index)
            new_high_ti=neg_len.loc[neg_len.mean_rel_len==neg_len["mean_rel_len"].max(),"ti_value"].squeeze().min()
        while new_low_ti > new_high_ti:
            pos_len=pos_len.drop(pos_len[pos_len["ti_value"]==new_low_ti].index)
            new_low_ti=pos_len.loc[pos_len.mean_rel_len==pos_len["mean_rel_len"].min(),"ti_value"].squeeze().max()
        # df.drop(df[df['age'] == 25].index)

        # pos_len[pos_len.mean_rel_len==pos_len["mean_rel_len"].min()]
        # neg_len[neg_len.mean_rel_len==neg_len["mean_rel_len"].max()]
        # print(f"pos len\n{pos_len}")
        # print(f"neg len\n{neg_len}")
        if not numpy.isnan(new_low_ti):
            lowerbound=new_low_ti
        # print(lowerbound)
        #pos_df.loc[pos_df.rel_len_val==pos_df.rel_len_val.min(),"rel_len_val"].squeeze()
        if not numpy.isnan(new_high_ti):
            upperbound=new_high_ti
        # print(upperbound)
        """Check the new values against the old ones and if they both didn't change be done"""
        
        if lowerbound==current_min:
            min_change_flag=False
        else:
            min_change_flag=True

        if upperbound==current_max:
            max_change_flag=False
        else:
            max_change_flag=True
        
    """Find the TI value with the closest relative length and set it as the threshold"""
    ten_sample_df["squared_len"]=ten_sample_df["mean_rel_len"]
    selected_threshold=ten_sample_df.loc[ten_sample_df.squared_len==ten_sample_df.squared_len.min(),"ti_value"].squeeze()

    if type(selected_threshold)==pd.Series:
        working_df=ten_sample_df[ten_sample_df.squared_len==ten_sample_df.squared_len.min()]
        if working_df.mean_rel_len.max()>0:
            working_df=working_df[working_df.mean_rel_len>=0]
            selected_threshold=working_df.loc[working_df.mean_rel_len==working_df.mean_rel_len.min(),"ti_value"].squeeze().max()
        else:
            working_df=working_df[working_df.mean_rel_len<0]
            selected_threshold=working_df.loc[working_df.mean_rel_len==working_df.mean_rel_len.max(),"ti_value"].squeeze().min()
    
    population_slice=ti_threshold_slicer(working_group_df,ti_name,selected_threshold,
                                              factors_list=group_factor)
    pop_std=population_slice["rel_len"].std()
    pop_max=population_slice["rel_len"].max()
    pop_min=population_slice["rel_len"].min()
    pop_med=population_slice["rel_len"].median()

    
    
    left_out_slice=ti_threshold_slicer(left_out_gully_df,ti_name,selected_threshold,factors_list=group_factor)
    left_out_mean=left_out_slice["rel_len"].mean()
    return(left_out_slice,{"full_gully_id":current_grouping_value,"threshold_value":selected_threshold,"population_mean":current_rel_len,
                           "error":left_out_mean,"population_min":pop_min,"population_median":pop_med,"population_max":pop_max, "population_std":pop_std})

def leave_one_out_worker(parms_list):
    print(f"starting {parms_list[1:]}")
    try:
        if len(parms_list)==4:
            group_df,ti_name,group,full_combo_id=parms_list
        elif len(parms_list)==5:
            group_df,ti_name,group,group_level,full_combo_id=parms_list
        directory_path=f"E:\\DEP_nrcs_gully_test6\\leave_one_out\\{group}"
        df_file_name=f"{ti_name}_fcid_{full_combo_id}_{group}_df.pkl"
        result_dict_file_name=f"{ti_name}_fcid_{full_combo_id}_{group}_dict.pkl"
    
        df_save_path=os.path.join(directory_path,df_file_name)
        dict_save_path=os.path.join(directory_path, result_dict_file_name)

        error_pickle_path=os.path.join(directory_path,f"error_log_{ti_name}_fcid_{full_combo_id}_{group}.txt")

        results_df,results_dict=leave_one_out(group_df,ti_name,"full_combo_id",full_combo_id)
        results_df.to_pickle(df_save_path)
        write_dict_pickle(results_dict,dict_save_path)


        # if (not os.path.exists(dict_save_path) or not os.path.exists(df_save_path)) and (not os.path.exists(error_pickle_path)):
        #     results_df,results_dict=leave_one_out(group_df,ti_name,"full_combo_id",full_combo_id)
        #     results_df.to_pickle(df_save_path)
        #     write_dict_pickle(results_dict,dict_save_path)

        # else:
        #     print(f"file exists for {parms_list[1:]}, moving on")
        return_list=parms_list[1:]+["success"]    

    except Exception as e:
        print(e)
        with open() as err_file:
            err_file.write()
        tb_str=''.join(tb.format_exception(None, e, e.__traceback__))
        return_list=parms_list[1:]+["failure"]
        error_pickle_path=os.path.join(directory_path,f"error_log_{ti_name}_fcid_{full_combo_id}_{group}.txt")#opj(f"E:\\DEP_nrcs_gully_test6\\gap_dist_processing",opj(huc12[:8],f"error_parms_list_r{resolution}w{wkid}h{huc12}s{snap}"))
        error_list=return_list.append(tb_str)
        write_list_pickle(error_list,error_pickle_path)
        
        # pass    

    return(return_list)

if __name__ == '__main__':
    cpus_to_use=os.cpu_count()
    full_results_df=pd.read_pickle(r'E:\DEP_nrcs_gully_test6\gap_distance_results\cleaned_full_data_subset_for_stats.pkl')
    resolutions=[1]#3,2,1]
    snaps=[3,6,9]
    groupings=["huc_12","full_domain","state","mlra_id"]#
    ti_list=["sca","gord","gord_change","spi","mod_spi"]#[]#["gord_change"]#_change"]#,"spi","mod_spi","cti"]#["mod_spi"]#["sca","spi"]#["sca","spi","mod_spi","cti"]
    combinations=[[res,snp,group,ti_name] for res in resolutions for snp in snaps for group in groupings for ti_name in ti_list]
    for res,snap,group,ti_name in combinations:
        # for current_group in groupings:
        directory_path=f"E:\\DEP_nrcs_gully_test6\\leave_one_out\\{group}"    
        if not os.path.exists(directory_path):
            os.makedirs(directory_path)
        
        if group=="full_domain":
            res_snp_slice_df=full_results_df[(full_results_df.res==res)&(full_results_df.snap_dist==snap)]
            combo_ids_list=res_snp_slice_df.full_combo_id.unique()
            # group_df,ti_name,group,full_combo_id
            
            # runner_info_list=[[res_snp_slice_df,ti_name,group,full_combo_id] for full_combo_id in combo_ids_list]
            

            """BLOCK TO FILTER ALREADY COMPLETED FILES AND PREVENT OVERWRITING"""
            full_info_list=[[res_snp_slice_df,ti_name,group,full_combo_id] for full_combo_id in combo_ids_list]
            runner_info_list=[]
            for parms_list in full_info_list:    
                ti_name,group,full_combo_id=parms_list[1:]
                directory_path=f"E:\\DEP_nrcs_gully_test6\\leave_one_out\\{group}"
                df_file_name=f"{ti_name}_fcid_{full_combo_id}_{group}_df.pkl"
                result_dict_file_name=f"{ti_name}_fcid_{full_combo_id}_{group}_dict.pkl"
        
                df_save_path=os.path.join(directory_path,df_file_name)
                dict_save_path=os.path.join(directory_path, result_dict_file_name)

                error_pickle_path=os.path.join(directory_path,f"error_log_{ti_name}_fcid_{full_combo_id}_{group}.txt")
                if (not os.path.exists(dict_save_path) or not os.path.exists(df_save_path)) and (not os.path.exists(error_pickle_path)):
                    runner_info_list.append(parms_list)
            

            if len(runner_info_list) > 0:
                with mp.Pool(processes=cpus_to_use) as pool:
                    
                    result = pool.map_async(leave_one_out_worker, runner_info_list) 
                    write_list_pickle(result.get(),f"E:\\DEP_nrcs_gully_test6\\leave_one_out\\{group}\\{ti_name}_{res}_{snap}_logger.pkl")
                    pool.close()
                    pool.join()
            else:
                print(f'Runner info empty for {res} res, {snap} snap, {ti_name} ti, {group}')
        else:
            res_snp_slice_df=full_results_df[(full_results_df.res==res)&(full_results_df.snap_dist==snap)]
            group_list=res_snp_slice_df[group].unique()
            
            for group_level in group_list:
                cur_level_df=res_snp_slice_df[res_snp_slice_df[group]==group_level]
                combo_ids_list=cur_level_df.full_combo_id.unique()
                # runner_info_list=[[cur_level_df,ti_name,group,group_level,full_combo_id] for full_combo_id in combo_ids_list]
                
                
                """BLOCK TO FILTER ALREADY COMPLETED FILES AND PREVENT OVERWRITING"""
                full_info_list=[[cur_level_df,ti_name,group,group_level,full_combo_id] for full_combo_id in combo_ids_list]
                runner_info_list=[]
                for parms_list in full_info_list:
                    # temp_list=parms_list[1:]    
                    ti_name,group,group_level,full_combo_id=parms_list[1:]
                    directory_path=f"E:\\DEP_nrcs_gully_test6\\leave_one_out\\{group}"
                    df_file_name=f"{ti_name}_fcid_{full_combo_id}_{group}_df.pkl"
                    result_dict_file_name=f"{ti_name}_fcid_{full_combo_id}_{group}_dict.pkl"
            
                    df_save_path=os.path.join(directory_path,df_file_name)
                    dict_save_path=os.path.join(directory_path, result_dict_file_name)

                    error_pickle_path=os.path.join(directory_path,f"error_log_{ti_name}_fcid_{full_combo_id}_{group}.txt")
                    if (not os.path.exists(dict_save_path) or not os.path.exists(df_save_path)) and (not os.path.exists(error_pickle_path)):
                        runner_info_list.append(parms_list)
                    
                # """Code for debugging"""
                # # temp_debug_list=[]
                # for parms_list in runner_info_list:
                #     # print(parms_list[3])
                #     if parms_list[3]!='102701010202':
                #         continue        
                # # temp_debug_list.append(parms_list)
                # # runner_info_list=temp_debug_list
                    
                #     else:
                #         print(len(runner_info_list))
                #         print(runner_info_list[0])
      
                if len(runner_info_list) > 0:
                    with mp.Pool(processes=cpus_to_use) as pool:
                    
                        result=pool.map_async(leave_one_out_worker, runner_info_list) 
                        write_list_pickle(result.get(),f"E:\\DEP_nrcs_gully_test6\\leave_one_out\\{group}\\{group_level}_{ti_name}_{res}_{snap}_logger.pkl")
                        pool.close()
                        pool.join()
                else:
                    print(f'Runner info empty for {res} res, {snap} snap, {ti_name} ti, {group} group, {group_level} level')  

# %%
