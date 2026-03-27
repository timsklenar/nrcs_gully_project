#%%
import arcpy
import sys
sys.path.append(r"C:\git_repos\tsklenar\dep_utilities")
import tim_utils
from tim_utils import read_a_pickle,write_dict_pickle,write_list_pickle
from arcgis.features import GeoAccessor
import pandas as pd
import os
from os.path import join as opj
import shutil
import traceback as tb

arcpy.CheckOutExtension("spatial")
import arcpy.sa


arcpy.env.overwriteOutput = True




expected_num_args=5

run_info=sys.argv

# #running one that failed 
# run_info=['valid_flows_areas.py', '3', '26915', '071100080401', '9']

for each in sys.argv:
    if "jupyter" in each:
        run_info=[sys.argv[0]]

if len(run_info) == 1:
    # res,wkid,huc,snap_dist=[2, '26915', "102300031403", 9]# print("running from terminal")
    pass

elif len(run_info) == expected_num_args:
    # print("Running from another python script")
    res,wkid,huc,snap_dist=run_info[1:]
    

else:   
    print("Wrong number of sys.arv values")

#%%
def ValidFlowAreas(resolution,huc12,projection_WKID,snap_distance):
    
    
   

    locDict,locDictVer=tim_utils.PathsDictionaryMaker(resolution=resolution,huc12=huc12,projection_WKID=projection_WKID,snap_distance=snap_distance)
    # ti_thresholds_dict=tim_utils.read_a_pickle(ti_thresholds_dict_pkl)

    huc8=huc12[:8]

    processing_directory_path=opj(locDictVer["gully_processing"],"gap_dist_processing",huc8)
    # print(processing_directory_path)

    gdb_name=f"{huc12}_{resolution}m_res_{snap_distance}m_snap.gdb"
        
    processing_gdb=opj(processing_directory_path,gdb_name)
    
    valid_flow_areas_tif=opj(processing_directory_path,f"valid_prediction_area_raster_{resolution}m_{projection_WKID}_{huc12}_{snap_distance}m.tif")
    flow_dir=locDictVer["ag_fd"]
    ti_sca=locDictVer["specific_contributing_area_raster"]
    ti_spi=locDictVer["stream_power_raster"]
    ti_mod_spi=locDictVer["modified_stream_power_raster"]
    ti_cti=locDictVer["compound_topo_index_raster"]
    ti_gord=locDictVer["grid_order_change"]
    full_gord=locDictVer["GordRaster"]
    # print(processing_gdb)
    # print(ti_gord)
    # print(locDictVer["GordRaster"])
    # results_fd_path=opj(locDictVer["gully_base"],"gap_distance_results",huc8,huc12,f"flow_direction_h{huc12}_r{resolution}_s{snap_distance}.tif")
    
    tif_results_suffix=f"h{huc12}_r{resolution}_s{snap_distance}"
    tif_string_to_replace=f"{resolution}m_{huc12}"
    tis_loc_list=[flow_dir,ti_sca,ti_spi,ti_mod_spi,ti_cti,ti_gord,full_gord]
    full_input_list=tis_loc_list[:]
    

    # print(tis_loc_list)

    valid_flow_dir,valid_sca,valid_spi,valid_mod_spi,valid_cti,valid_gord_change,valid_gord=[opj(os.path.dirname(ti_path),huc12,os.path.basename(ti_path)).replace(tif_string_to_replace,tif_results_suffix) for ti_path in tis_loc_list]

    tis_res_list=[valid_flow_dir,valid_sca,valid_spi,valid_mod_spi,valid_cti,valid_gord_change,valid_gord]
    
    # print(tis_res_list)

    
    # valid_gord=opj(os.path.dirname(ti_gord),huc12,os.path.basename(ti_gord))
    # print(valid_flow_dir)
    # print(valid_cti)
    # print(valid_sca)
    # print(valid_gord)
    full_input_list.append(valid_flow_areas_tif)
    arcpy.env.workspace=processing_gdb
    arcpy.env.scratchWorkspace="memory\\"
    # print(full_input_list)

    memory_name_prefix=locDictVer["memory_name_prefix"]

    # checker_flag=0
    for current_input in full_input_list:
        if not os.path.exists(current_input):
            print(f"{current_input} doesn't exist")
            raise FileNotFoundError(f"one or more missing inputs for {[resolution,huc12,projection_WKID,snap_distance]} check {current_input}")
            

    
    runner_flag=0
    for index,current_ti_raster in enumerate(tis_loc_list):
        # print(current_ti_raster)
        # print(current_ti_raster)
        # print(tis_res_list[index])
        # print(current_ti_raster)
        current_save_path=str(tis_res_list[index])
        if "D:\\" in current_save_path:
            fixed_save_path=current_save_path.replace("D:\\","E:\\")
        elif "M:\\" in current_save_path:
            fixed_save_path=current_save_path.replace("M:\\","E:\\")
        else:
            fixed_save_path=current_save_path
        # print(current_save_path)
        # print(fixed_save_path)

        # print(current_ti_raster.replace("D:\\","E:\\"))
        # print(valid_flow_areas_tif)

        if not os.path.exists(os.path.dirname(fixed_save_path)):
            os.makedirs(os.path.dirname(fixed_save_path))

        # delete_flag=False
        # if os.path.isfile(fixed_save_path):
            # print(f"{fixed_save_path} already exists, deleting related files")
       
        # fixed_path_dir=os.path.dirname(fixed_save_path)
        # tif_filename=os.path.basename(fixed_save_path)

        # no_ext_filename=tif_filename.split(".")[0]
        # # delete_flag=True
        # # print(fixed_path_dir)
        # # print(no_ext_filename)
        # dir_list=os.listdir(fixed_path_dir)
        # # if delete_flag==True:
        # for each_file in dir_list:
        #     if no_ext_filename in each_file:
        #         # print(each_file)
        #         full_path_with_ext=os.path.join(fixed_path_dir,each_file)
        #         os.remove(full_path_with_ext)

        # if not os.path.isfile(fixed_save_path):   
        current_extract_raster=arcpy.sa.ExtractByMask(current_ti_raster,valid_flow_areas_tif)
        current_extract_raster.save(fixed_save_path)
        if runner_flag == 0:
            print(f"working on {huc12} with res {resolution} and snap {snap_distance}")
        runner_flag+=1
        # else:
        #     print(f"{fixed_save_path} already exists, moving on")


        # index+=1
    
         

if __name__ == "__main__":
    try:
        ValidFlowAreas(res,huc,wkid,snap_dist)
    except Exception as e:
        
        print(f"error on {run_info[1:]}, moving on")
        tb_str=''.join(tb.format_exception(None, e, e.__traceback__))
        print(type(tb_str))
        error_list=run_info
        error_list.append(tb_str)
        print(error_list)
        pickle_path=opj(f"E:\\DEP_nrcs_gully_test6\\gap_dist_processing",huc[:8],huc,f"valid_flow_areas_error_r{res}w{wkid}h{huc}s{snap_dist}.pkl")
        if not os.path.exists(os.path.dirname(pickle_path)):
            os.makedirs(os.path.dirname(pickle_path))
        write_list_pickle(error_list,pickle_path)