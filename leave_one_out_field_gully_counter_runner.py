#%%
import subprocess
from tqdm import tqdm
import multiprocessing as mp
import math
import os
import shutil
import arcpy
import pickle
import datetime
import sys
import random

import pandas as pd
import traceback as tb

sys.path.insert(0, os.path.abspath(r"C:\git_repos\tsklenar\dep_utilities"))
import tim_utils
from tim_utils import write_dict_pickle,write_list_pickle,read_a_pickle

#%%

# """Making a run dictionary with thresholds on a calibration level basis"""

# loo_run_dict={}
# loo_run_list=[]
# resolutions=[1,2,3]
# snap_distances=[3,6,9]
# ti_names=["gord","gord_change","mod_spi","sca","spi"]
# calibration_levels=loo_results_df.calibration_scale.unique()
# cur_thresh_val=0.0
# cur_combinations_list=[]

# for calibration_level in calibration_levels:
#     for ti_name in ti_names:
#         for resolution in resolutions:
#             for snap_distance in snap_distances:
#                 # loo_results_res_snp_df=loo_results_df[]
                
#                 # print(calibration_levels)
#                 # print(type(calibration_levels))
                
#                 cur_cal_df=loo_results_df[(loo_results_df.res == resolution)&(loo_results_df.snap_dist == snap_distance)
#                                           &(loo_results_df.ti_name == ti_name)&(loo_results_df.calibration_scale == calibration_level)]
#                 huc_12s=cur_cal_df.huc_12.unique()
                
#                 if calibration_level=="full_domain":
#                     cur_thresh_val=cur_cal_df.threshold_value.dropna().mean()
#                     for huc_12 in huc_12s:
#                         cur_combo=[calibration_level,ti_name,resolution,snap_distance,huc_12,cur_thresh_val]
#                         loo_run_list.append(cur_combo)   

                        
#                 #         cur_combinations_list.append(cur_combo)
#                 # loo_run_list.append(cur_combinations_list)   

# print(len(loo_run_list))
# print(loo_run_list)

def runner_worker(run_params_list):
    try:
        start_time=datetime.datetime.now()
        huc_12=[run_params_list]
        # calibration_scale,ti_name,resolution,snap_distance,huc_12,ti_threshold_value=run_params_list
        # resolution=run_params_list[0]
        # current_WKID=run_params_list[1]
        # current_HUC_12=run_params_list[2]
        print(f"Running HUC12 {huc_12} via subprocess")#{calibration_scale} level {ti_name} in {resolution}m res & {snap_distance}m snap in HUC12 {huc_12}  via subprocess")
        run_list=["python", "field_gully_counter.py"]+huc_12#run_params_list#, f"{resolution}", f"{current_WKID}", f"{current_HUC_12}"]
        subprocess.run(run_list)
        end_time=datetime.datetime.now()
        time_diff=end_time-start_time
        time_diff_string=str(time_diff)
        print(f"Process run time for HUC12 {huc_12}: "+time_diff_string)#{calibration_scale} level {ti_name} in {resolution}m res & {snap_distance}m snap in HUC12 {huc_12}: "+time_diff_string)
        
        # print(f" {current_HUC_12} with WKID:{current_WKID} in {resolution}m resolution: "+time_diff_string)
        #update_progress_bar()
    except Exception as e:
        tb_str=''.join(tb.format_exception(None, e, e.__traceback__))
        # print(type(tb_str))
        print(tb_str)
        print(f"an error occured on {run_params_list}")
        # errors_list.append(run_params_list)





if __name__ == '__main__':
    total_start_time=datetime.datetime.now()
    
    """list for a full run"""
    loo_results_df=pd.read_pickle(r"e:\DEP_nrcs_gully_test6\leave_one_out\leave_one_out_results_df_appended_st_mlra.pkl")
    loo_run_list=list(loo_results_df.huc_12.unique())
    
    # loo_run_list=["101500041403"]

    # list_length=len(loo_run_list)
    # previous_break=0
    # for each in range(1,5):
    #     cur_break=math.ceil(each*(list_length/4))
    #     cur_list=loo_run_list[previous_break:cur_break]
    #     write_list_pickle(cur_list,fr"e:\DEP_nrcs_gully_test6\leave_one_out\loo_run_list_batch_{each}")
    #     previous_break=cur_break
    # """partial runlist for missing field boundaries set"""
    # # loo_run_list=read_a_pickle(r"e:\DEP_nrcs_gully_test6\gullylines_stats_missing_hucs_list.pkl")
    # loo_run_list=['102801010911']#, '102801011002', '102801011601']#['102701030402']# 
    
    # loo_run_list=[loo_run_list[0]]
    # errors_list=mp.Manager().list()
    # pickle_dict_path=r"D:\DEP_nrcs_gully_test6\run_pickles\hucs_returned_and_dems_exist_dict_2025_01_23_11_00_26.pkl"
    # run_dictionary=read_a_pickle(pickle_dict_path)
    #{1: {'26914': ['102400060304'], '26915': ['070802050807']}, 
    #                 2: {'26914': ['102100070602', '102100090406', '102400060304', '102702050101', '102702060102', '102702060805', '102702070207'],
    #                     '26915': ['070801030408', '070801050302', '070802011102', '070802050807', '071000040910', '071000070702', '071000080502', 
    #                               '071000080602', '071000080701', '071000090708', '071100060101', '071100060202', '071100060307', '071100080401', 
    #                               '071300100203', '102300010607', '102300030509', '102300031003', '102300031403', '102300050303', '102300070305', 
    #                               '102400010302', '102701030402', '102801011002', '102801011601', '110300110307']}, 
    #                 3: {'26914': ['102400060304'], 
    #                     '26915': ['070801030408', '070801050302', '070802011102', '070802050807', '071000040910', '071000070702', '071000080502', 
    #                               '071000080602', '071000080701', '071000090708', '102300010607', '102300030509', '102300031003', '102300031403', 
    #                               '102300050303', '102300070305', '102400010302']}}
    # print(run_dictionary)

    # flattened_run_list=[]
    

    # for resolution, WKID_HUC_dict in run_dictionary.items():
    #     # print(resolution)
    #     for current_WKID, current_HUC_12s_list in WKID_HUC_dict.items():
    #         # print(current_WKID)
    #         for current_HUC_12 in current_HUC_12s_list:
    #             # print(current_HUC_12)
    #             # if current_HUC_12 in root_dir_list:
    #             #     print(f"HUC12 {current_HUC_12} already run, continuing")
    #             #     continue  
                
    #             # else:
    #             flattened_run_list.append([resolution,current_WKID,current_HUC_12])

    # print(flattened_run_list)

    #test using only first ones
    # first_third=int(math.floor(len(flattened_run_list)/3))+1
    # flattened_run_list=flattened_run_list[first_third*2:]
    # print(flattened_run_list)
    
    # def update_progress_bar(_):
    #     progress_bar.update()
    
    # progress_bar = tqdm(total=len(flattened_run_list))

    # for each in flattened_run_list:
    #     runner_worker(each)
    # for each in range(1,5):
    #     loo_run_list=read_a_pickle(fr"e:\DEP_nrcs_gully_test6\leave_one_out\loo_run_list_batch_{each}")
        # print(loo_run_list[0],loo_run_list[-2:-1])

    # loo_run_list=read_a_pickle(r"e:\DEP_nrcs_gully_test6\leave_one_out\loo_run_list_batch_2.pkl")
    # for each in (3,4):
    #     cur_batch=read_a_pickle(f"e:\\DEP_nrcs_gully_test6\\leave_one_out\\loo_run_list_batch_{each}.pkl")
    #     loo_run_list.append(cur_batch)
    
    cpus_to_use=os.cpu_count()#math.floor(os.cpu_count()*(3/4))#5#
    pool = mp.Pool(processes=cpus_to_use,maxtasksperchild=1)

    pool.map_async(func=runner_worker,iterable=loo_run_list)#flattened_run_list)#,callback=update_progress_bar)
    
    pool.close()
    pool.join()
    # print(errors_list)
    total_end_time=datetime.datetime.now()
    total_time_diff=total_end_time-total_start_time
    print("Total run time: "+str(total_time_diff))

