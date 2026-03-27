import sys
sys.path.append(r"C:\git_repos\tsklenar\dep_utilities")
import tim_utils
from tim_utils import read_a_pickle,write_dict_pickle,write_list_pickle
import math
import multiprocessing as mp
import os
from os.path import join as opj
import datetime
import subprocess
import arcpy
arcpy.CheckOutExtension("spatial")
import arcpy.sa

# tim_utils.check_m_drive()

total_start_time=datetime.datetime.now()
arcpy.env.overwriteOutput = True


def runner_worker(run_params_list):
    try:
        start_time=datetime.datetime.now()
        resolution,current_WKID,current_HUC_12,current_snap_distance,current_flowpath_id_list_path=run_params_list
        print(f"Running flowpath {current_flowpath_id_list_path} in {current_HUC_12} with {resolution}m res and a snap dist of {current_snap_distance}m via subprocess")
        run_list=["python", "gap_distance_mp_async.py", f"{resolution}", f"{current_WKID}", f"{current_HUC_12}",f"{current_snap_distance}",f"{current_flowpath_id_list_path}"]
        subprocess.run(run_list)
        end_time=datetime.datetime.now()
        time_diff=end_time-start_time
        time_diff_string=str(time_diff)
        print(f"Process run time for flowpath {current_flowpath_id_list_path} in {current_HUC_12} with {resolution}m res and a snap dist of {current_snap_distance}m: {time_diff_string}")
        #update_progress_bar()
    except:
        print(f"an error occured on {run_params_list}")

        pass
        # errors_list.append(run_params_list)

def UniqueIDListMaker(resolution,huc12,projection_WKID,snap_distance):
    
    
   

    locDict,locDictVer=tim_utils.PathsDictionaryMaker(resolution=resolution,huc12=huc12,projection_WKID=projection_WKID,snap_distance=snap_distance)
    # ti_thresholds_dict=tim_utils.read_a_pickle(ti_thresholds_dict_pkl)

    huc8=huc12[:8]

    processing_directory_path=os.path.join(locDictVer["gully_processing"],"gap_dist_processing",huc8)
    # print(processing_directory_path)

    gdb_name=f"{huc12}_{resolution}m_res_{snap_distance}m_snap.gdb"
        
    processing_gdb=os.path.join(processing_directory_path,gdb_name)
    
    # print(processing_gdb)

    arcpy.env.workspace=processing_gdb
    arcpy.env.scratchWorkspace="memory\\"
    
    memory_name_prefix=locDictVer["memory_name_prefix"]

    snapped_gully_heads=f"snapped_gullies_feature_{huc12}_{resolution}m_res_{snap_distance}m_snap"
    # snapped_gullies_feature_102300031403_3m_res_9m_snap
    unique_ids=[]
    # print(os.path.exists(processing_gdb))
    # print(next(arcpy.da.Walk(processing_gdb)))

    # for root, dirs, datasets in arcpy.da.Walk(processing_gdb):
    #     for ds in datasets:
    #         print(os.path.join(root, ds))

    # with arcpy.EnvManager(workspace=processing_gdb):
    #     print(arcpy.da.)
    if arcpy.Exists(snapped_gully_heads):
        with arcpy.da.SearchCursor(snapped_gully_heads,"unique_flowpath_number") as ids_list:
            for each_id in ids_list:
                unique_ids.append(each_id[0])
    else:
        print(f"{snapped_gully_heads} doesn't exist in {processing_gdb}")
        unique_ids=''
    return(unique_ids,locDict,locDictVer)

if __name__ == '__main__':

    # print(len(completed_list))
    # errors_list=mp.Manager().list()
    # pickle_dict_path=r"D:\DEP_nrcs_gully_test6\hucs_returned_and_dems_exist_dict"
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
    # print(run_dictionary)
    

    # #This uses the completed precprocessing list to make a runlist
    # # completed_list=read_a_pickle(r"E:\DEP_nrcs_gully_test6\gap_dist_processing\completed_preproc.pkl")
    # gap_dist_results_errors=read_a_pickle(r"E:\DEP_nrcs_gully_test6\gap_distance_results\results_errors_list.pkl")
    # completed_list=gap_dist_results_errors
    # flattened_run_list=[]
    # for parms_list in completed_list:
    #     # print(parms_list)
    #     # if parms_list[0] == 2 or parms_list[0] == 3:
    #     resolution,wkid,huc12,snap_distance=parms_list
    #     huc8=huc12[:8]
    #     skip_list_name=f"skip_list_{huc12}_{resolution}m_res_{snap_distance}m_snap"
    #     skip_list_path=os.path.join(os.path.join(r"E:\DEP_nrcs_gully_test6\gap_dist_processing",huc8),skip_list_name)
    #     # print(skip_list_path)
    #     if os.path.exists(skip_list_path):
    #         current_skip_list=read_a_pickle(skip_list_path)
    #     else:
    #         # print(f"no skip list on {parms_list}")
    #         current_skip_list=[]
    #     unique_id_list,locDict,locDictVer=UniqueIDListMaker(resolution,huc12,wkid,snap_distance)
    #     # print(f"uniq ids: {unique_id_list}")
    #     # print(f"skips: {current_skip_list}")
    #     fixed_id_list=[]
    #     processing_directory_path=os.path.join(locDictVer["gully_processing"],huc8)
    #     for each_id in unique_id_list:
    #         # id_str=str(each_id)
    #         # if id_str[1] != "0":
    #         #     print(parms_list,each_id)
    #         if each_id not in current_skip_list:
    #             fixed_id_list.append(each_id)
        
    #     # print(f"fixed list: {fixed_id_list}")
    #     memory_name_prefix=locDictVer["memory_name_prefix"]
    #     unique_id_list_path=os.path.join(locDictVer["gully_processing"],"gap_dist_processing",huc8,f"unique_ids_list_{memory_name_prefix}.pkl")
    #     # print(unique_id_list_path)
    #     write_list_pickle(fixed_id_list,unique_id_list_path)
    #     parms_list.append(unique_id_list_path)
    #     # print(parms_list)
    #     # print(temp_list)
    #     flattened_run_list.append(parms_list)
    #     # print(flattened_run_list)

                    
    # print(len(flattened_run_list))
    # print(flattened_run_list[:5])          
    # write_list_pickle(flattened_run_list,os.path.join(locDictVer["gully_processing"],"results_errors_flattened_list.pkl"))#"full_flattened_runlist.pkl"))#f"flattened_2_to_3_m_runlist.pkl"))
    
    
    # # snap_distance_list=[3,6,9]
    # # fixed_dict={}
    # # for resolution, WKID_HUC_dict in run_dictionary.items():
    # #     fixed_dict[resolution]={}
    # #     # print(resolution)
    # #     for current_WKID, current_HUC_12s_list in WKID_HUC_dict.items():
    # #         fixed_dict[resolution][current_WKID]={}
    # #         # print(current_WKID)
    # #         for current_HUC_12 in current_HUC_12s_list:
    # #             fixed_dict[resolution][current_WKID][current_HUC_12]=[]
    # #             # print(current_HUC_12)
    # #             # if current_HUC_12 in root_dir_list:
    # #             #     print(f"HUC12 {current_HUC_12} already run, continuing")
    # #             #     continue  
    # #             # for current_resolution in resolutions_list:
    # #             #     current_run_list=[]
    # #             #     for each_list in snap_run_list:
    # #             #         if each_list[0]==current_resolution:
    # #             #             current_run_list.append(each_list)
    # #             # else:
    # #             for current_snap in snap_distance_list:
    # #                 current_unique_ids_list,locDict,locDictVer=UniqueIDListMaker(resolution,current_HUC_12,current_WKID,current_snap)    
    # #                 fixed_dict[resolution][current_WKID][current_HUC_12]=current_unique_ids_list
    # #                 for current_unique_id in current_unique_ids_list:
    # #                     flattened_run_list.append([resolution,current_WKID,current_HUC_12,current_snap,current_unique_id])

    # # print(fixed_dict)
    # # flattened_run_list=read_a_pickle(os.path.join("D:\\DEP_nrcs_gully_test6","flattened_gap_dist_runlist.pkl"))


    # # fast_run_list=[]
    # # errors_list=[]
    # # complete_list=[]
    # # big_tif=[]
    # # skip_list_length=0
    # # fast_total=0
    # # for current_parms in flattened_run_list:
    # #     resolution,current_WKID,current_HUC_12,current_snap,unique_flowpath_id=current_parms
    # #     pkl_mem_name=f"r{resolution}w{current_WKID}h{current_HUC_12}s{current_snap}"
    # #     pkl_unique_dataset_name=f"{pkl_mem_name}id{unique_flowpath_id}"
    # #     mem_name=f"r{resolution}_p{current_WKID}_h{current_HUC_12}_s{current_snap}"
    # #     # f"r{resolution}_p{projection_WKID}_h{huc12}_s{snap_distance}"
    # #     unique_dataset_name=f"{mem_name}_id{unique_flowpath_id}"
    # #     processing_directory_path=opj("D:\\DEP_nrcs_gully_test6\\","gap_distance_results",current_HUC_12[:8],current_HUC_12)
    # #     composite_save_path=opj(processing_directory_path,f"composite_raster_{unique_dataset_name}.tif")
    # #     error_pkl_name=f"gap_distance_error_{pkl_unique_dataset_name}.pkl"
    # #     error_pkl_path=opj(r"D:\DEP_nrcs_gully_test6\gap_distance_results","errors",current_HUC_12[:8],current_HUC_12,error_pkl_name)
    # #     skip_list_pkl=rf"D:\DEP_nrcs_gully_test6\gap_dist_processing\{current_HUC_12[:8]}\skip_list_{current_HUC_12}_{resolution}m_res_{current_snap}m_snap"
        
        
    # #     # D:\DEP_nrcs_gully_test6\gap_distance_results\errors\07080103\070801030408
    # #     # gap_distance_error_r2w26915h070801030408s3id10246
    # #     # print(error_pkl_path)
    # #     if os.path.exists(error_pkl_path):
    # #         errors_list.append(current_parms)
    # #     if os.path.exists(composite_save_path):
    # #         complete_list.append(composite_save_path)
    # #         if int(unique_flowpath_id) > 70000:
    # #             big_tif.append(composite_save_path)
    # #     if not os.path.exists(composite_save_path):
    # #         if not os.path.exists(error_pkl_path):
    # #             if int(unique_flowpath_id) < 70000:
    # #                 if os.path.exists(skip_list_pkl):
    # #                     skip_list=read_a_pickle(skip_list_pkl)
    # #                     print(skip_list)
            
    # #                 if not unique_flowpath_id in skip_list:
    # #                     fast_run_list.append(current_parms)
    # #                 else:
    # #                     skip_list_length+=1
    # #     if unique_flowpath_id < 70000:
    # #         fast_total+=1
    # #     # if os.path.exists()        


    

    # # print(len(big_tif))
    # # print(len(errors_list))
    # # print(len(complete_list))
    # # print(len(fast_run_list))
    # # print(len(flattened_run_list))
    # # print(fast_total)
    # # print(fast_run_list)
    # # print(skip_list_length)

    # # print(flattened_run_list)
    # # print(len(flattened_run_list))

    # # write_dict_pickle(fixed_dict,os.path.join(locDictVer["gully_base"],f"run_parm_dict.pkl"))
    # # write_list_pickle(flattened_run_list,os.path.join(locDictVer["gully_base"],f"flattened_gap_dist_runlist.pkl"))
    # # print(flattened_run_list)

  
    cpus_to_use=os.cpu_count()-1#math.floor(os.cpu_count()*(3/4))#
    
    
    # current_run_list=temp_run_list[:5]
    full_runlist=read_a_pickle(os.path.join(r"E:\DEP_nrcs_gully_test6","results_errors_flattened_list.pkl"))#"full_flattened_runlist.pkl"))#"flattened_2_to_3_m_runlist.pkl"))
    print(len(full_runlist))
    res_list=[1,2,3]
    snap_list=[3,6,9]
    
    batch_run_list=[]
    
    for each_res in res_list:
        for each_snap in snap_list:
            temp_run_list=[]
            for each_parms_list in full_runlist:
                # print(each_parms_list[1])
                if int(each_parms_list[0]) == each_res and int(each_parms_list[3]) == each_snap:
                    temp_run_list.append(each_parms_list) 
            batch_run_list.append(temp_run_list)

    
    batch_run_list.reverse()   
    print(len(batch_run_list))
    print(len(batch_run_list[0]))
    print(batch_run_list[0][:5])

    # temp_run_list=read_a_pickle(os.path.join(r"E:\DEP_nrcs_gully_test6","flattened_2_to_3_m_runlist.pkl"))
    # current_run_list=[]
    # for each_parms_list in temp_run_list:
    #     if each_parms_list[2] == "070802011102":
    #         current_run_list.append(each_parms_list) 
    
    # cpus_to_use=4#8
    # current_run_list=[[1,'26915','102300031403',3,10565], [1,'26915','102300050303',3,30127], [1,'26915','102300070305',3,60309]]
    # #read_a_pickle(fr"D:\DEP_nrcs_gully_test6\gap_distance_results\missing_tifs_list.pkl")
    # # print(current_run_list)
    # #file_fixer_list=[[1,'26915','102300031403',3,10565], [1,'26915','102300050303',3,30127], [1,'26915','102300070305',3,60309]]
    # #fast_run_list#flattened_run_list#[-10:]
    # # current_run_list.reverse()
    

    for index,current_run_list in enumerate(batch_run_list):
        print(f'Starting batch {index+1} of {len(batch_run_list)}')
        batch_start_time=datetime.datetime.now()
        pool = mp.Pool(processes=cpus_to_use,maxtasksperchild=1)

        pool.map_async(func=runner_worker,iterable=current_run_list)

        pool.close()
        pool.join()    

        
        batch_end_time=datetime.datetime.now()
        batch_time_diff=batch_end_time-batch_start_time
        print(f"Batch #{index+1} run time: "+str(batch_time_diff))

    # print(errors_list)
    total_end_time=datetime.datetime.now()
    total_time_diff=total_end_time-total_start_time
    print("Total run time: "+str(total_time_diff))
