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
sys.path.insert(0, os.path.abspath(r"C:\git_repos\tsklenar\dep_utilities"))
import tim_utils
from tim_utils import write_dict_pickle,write_list_pickle,read_a_pickle
total_start_time=datetime.datetime.now()
# start_time_string=datetime.datetime.strftime(datetime.datetime.now(), '%Y_%m_%d_%H_%M_%S')

# tim_utils.check_m_drive()


def runner_worker(run_params_list):
    try:
        start_time=datetime.datetime.now()
        resolution,current_WKID,current_HUC_12,current_snap_distance=run_params_list

        print(f"Running HUC12 {current_HUC_12} with WKID:{current_WKID} in {resolution}m resolution and a snap distance of {current_snap_distance}m via subprocess")
        run_list=["python", "gap_distance_preprocessing.py", f"{resolution}", f"{current_WKID}", f"{current_HUC_12}",f"{current_snap_distance}"]
        subprocess.run(run_list)
        end_time=datetime.datetime.now()
        time_diff=end_time-start_time
        time_diff_string=str(time_diff)
        print(f"Process run time for {current_HUC_12} with WKID:{current_WKID} in {resolution}m resolution and a snap distance of {current_snap_distance}m: "+time_diff_string)
        #update_progress_bar()
    except:
        print(f"an error occured on {run_params_list}")

        pass
        # errors_list.append(run_params_list)
    


# script_name="terrain_index_preprocessing.py"#"random_flowpath_generation.py"

# print(f"Total cpus: {os.cpu_count()}")
# print(f"CPUs in use: {cpus_to_use}")

if __name__ == '__main__':
    # errors_list=mp.Manager().list()
    # pickle_dict_path=r"D:\DEP_nrcs_gully_test6\run_pickles\hucs_returned_and_dems_exist_dict_2025_01_24_13_40_43.pkl"#"D:\DEP_nrcs_gully_test6\hucs_returned_and_dems_exist_dict"
    # run_dictionary=read_a_pickle(pickle_dict_path)
    # # run_dictionary={3: {'26915': ['070801050302']}}
    # #{1: {'26914': ['102400060304'], '26915': ['070802050807']}, 
    # #                 2: {'26914': ['102100070602', '102100090406', '102400060304', '102702050101', '102702060102', '102702060805', '102702070207'],
    # #                     '26915': ['070801030408', '070801050302', '070802011102', '070802050807', '071000040910', '071000070702', '071000080502', 
    # #                               '071000080602', '071000080701', '071000090708', '071100060101', '071100060202', '071100060307', '071100080401', 
    # #                               '071300100203', '102300010607', '102300030509', '102300031003', '102300031403', '102300050303', '102300070305', 
    # #                               '102400010302', '102701030402', '102801011002', '102801011601', '110300110307']}, 
    # #                 3: {'26914': ['102400060304'], 
    # #                     '26915': ['070801030408', '070801050302', '070802011102', '070802050807', '071000040910', '071000070702', '071000080502', 
    # #                               '071000080602', '071000080701', '071000090708', '102300010607', '102300030509', '102300031003', '102300031403', 
    # #                               '102300050303', '102300070305', '102400010302']}}
    # # print(run_dictionary)

    # flattened_run_list=[]
    # composite_list=[]
    # ##3,3 3,6 3,9 2,3 2,6 2,9 1,3 1,6 1,9
    # snap_distance_list=[3,6,9]#[6]#[9]#[3]#
    # for resolution, WKID_HUC_dict in run_dictionary.items():
        
    #     for current_snap in snap_distance_list: 
    #         temp_list=[]
    #         # print(resolution)
    #         # if resolution == 3:
    #         for current_WKID, current_HUC_12s_list in WKID_HUC_dict.items():
    #             # print(current_WKID)
    #             for current_HUC_12 in current_HUC_12s_list:
    #                 temp_list.append([resolution,current_WKID,current_HUC_12,current_snap])
    #                 # print(current_HUC_12)
    #                 # if current_HUC_12 in root_dir_list:
    #                 #     print(f"HUC12 {current_HUC_12} already run, continuing")
    #                 #     continue  
    #                 # for current_resolution in resolutions_list:
    #                 #     current_run_list=[]
    #                 #     for each_list in snap_run_list:
    #                 #         if each_list[0]==current_resolution:
    #                 #             current_run_list.append(each_list)
    #                 # else:
    #                 # for current_snap in snap_distance_list:    
    #                 #     flattened_run_list.append([resolution,current_WKID,current_HUC_12,current_snap])
    #         composite_list.append(temp_list)
    # print(composite_list)
    # composite_list.reverse()
    # print(len(composite_list))
    # print(composite_list[0])
    # # flattened_run_list.reverse()


    # random.shuffle(flattened_run_list)      
    # print(flattened_run_list[-5:])
    # print(flattened_run_list)
    # print(len(flattened_run_list))
    # # def update_progress_bar(_):
    #     progress_bar.update()
    
    # progress_bar = tqdm(total=len(flattened_run_list))

    # for each in flattened_run_list:
    #     runner_worker(each)
    # cpus_to_use=math.floor(os.cpu_count()*(3/4))
    # # current_run_list=flattened_run_list#[-10:]
    # # current_run_list.reverse()
    # # for snap_distance in snap_distance_list:
    # #     snap_run_list=[]
    # #     for parameter_list in flattened_run_list:
    # #         parms_list_current=parameter_list.append(snap_distance)
    # #         snap_run_list.append(parameter_list)
        
    # #     current_run_list.append(snap_run_list)
        
    # #     print(snap_run_list)
    #     # print(snap_run_list)
    #     # resolutions_list=[3,2,1]
        
    #     # for current_resolution in resolutions_list:
    #     #     current_run_list=[]
    #     #     for each_list in snap_run_list:
    #     #         if each_list[0]==current_resolution:
    #     #             current_run_list.append(each_list)

    # #Running HUC12 102400010302 with WKID:26915 in 1m resolution and a snap distance of 3 via subprocess 
    # # current_run_list.append([1,"26915","102400010302",3])
    # print(current_run_list)
    # # with mp.Pool(processes=cpus_to_use,maxtasksperchild=1) as pool:
    # #     print("mapping ...")
    # #     results = tqdm(pool.map_async(func=runner_worker,iterable=current_run_list,callback=update_progress_bar), total=len(current_run_list))
    # #     print("done")
    
    # completed_list=read_a_pickle(r"E:\DEP_nrcs_gully_test6\gap_dist_processing\completed_preproc.pkl")
    gap_dist_results_errors=read_a_pickle(r"E:\DEP_nrcs_gully_test6\gap_distance_results\results_errors_list.pkl")
    resolution_list=[1,2,3]
    snap_list=[3,6,9]
    # temp_list=[]
    composite_list=[]
    for each_res in resolution_list:
        for each_snap in snap_list:
            temp_list=[]
            for each_error_parm_list in gap_dist_results_errors:
                if each_error_parm_list[0]==each_res and each_error_parm_list[-1]==each_snap:
                    temp_list.append(each_error_parm_list)
            composite_list.append(temp_list)

    print(len(composite_list))
    composite_list.reverse()
  #%%  
    for batch_num,comp_list in enumerate(composite_list):
        # temp_run_list=[]
        # for parmslist in comp_list:
        #     if parmslist not in completed_list:
        #         temp_run_list.append(parmslist)
        # print(temp_run_list) 
        
        print(f"starting batch {batch_num+1} of {len(composite_list)}")   
        print(f"current batch size: {len(comp_list)}")
        # print(comp_list[:5])
        # temp_runlist=comp_list[:2]
        cpus_to_use=os.cpu_count()-1#math.floor(os.cpu_count()*(3/4))#
        
        # current_run_list=flattened_run_list
        # if batch_num >= 6:
        pool = mp.Pool(processes=cpus_to_use,maxtasksperchild=1)
        
        
        pool.map_async(func=runner_worker,iterable=comp_list)#temp_runlist)#

        pool.close()    
        pool.join()    

    # print(len(temp_run_list))
    # print(temp_run_list)

    # #0-25 stalled out
    # current_run_list=temp_run_list#[:25]


    # print(len(current_run_list))
    # print(current_run_list[:5])

    # cpus_to_use=os.cpu_count()-1#math.floor(os.cpu_count()*(3/4))#
    # # # current_run_list=flattened_run_list[-3:]

    # pool = mp.Pool(processes=cpus_to_use,maxtasksperchild=1)
    
    # # # current_run_list=flattened_run_list

    # pool.map_async(func=runner_worker,iterable=current_run_list)

    # pool.close()    
    # pool.join()    
    

    # def run_batch(current_run_list,cpus):
    #     pool = mp.Pool(processes=cpus,maxtasksperchild=1)

    #     pool.map_async(func=runner_worker,iterable=current_run_list)
    
    #     pool.close()
    #     pool.join()    
    
    # run_length=len(flattened_run_list)
    # number_of_batches=24
    # run_breaks=[math.floor(run_length*(x/number_of_batches)) for x in range(1,number_of_batches+1)]
    # # print(flattened_run_list[-10:])
    # flattened_run_list.reverse()
    # # print(flattened_run_list[-10:])
    # previous_break=0
    # for batch_number,current_break in enumerate(run_breaks):
        
    #     print(f"running batch #{batch_number+1} with combos from {previous_break} to {current_break}")
    #     runlist=flattened_run_list[previous_break:current_break]
    #     # print(runlist[:3])
    #     run_batch(runlist,cpus_to_use)
    #     previous_break=current_break

    
    # # print(errors_list)
    total_end_time=datetime.datetime.now()
    total_time_diff=total_end_time-total_start_time
    print("Total run time: "+str(total_time_diff))

