import arcpy
import os
import sys
import shutil

sys.path.append(r"C:\git_repos\tsklenar\dep_utilities")
import tim_utils
from tim_utils import read_a_pickle,write_dict_pickle,write_list_pickle

#%%
#['full_domain', 'gord', 1, 3, '070801020905', 7.0], ['full_domain', 'gord', 1, 3, '070801030408', 7.0]

run_parameters=sys.argv[1:]
calibration_scale,ti_name,resolution,huc_12=run_parameters
huc_8=huc_12[:8]
"""Make a raster with a given TI threshold"""
print("step 1")
base_dir=r"E:\DEP_nrcs_gully_test6"
remote_base_dir=r"\\abe-cylo\depdev\DEP_nrcs_gully_test6"
ti_name_base_dir={"gord":r"E:\DEP_nrcs_gully_test6",
                  "gord_change":r"E:\DEP_nrcs_gully_test6",
                  "mod_spi":r"\\abe-cylo\depdev\DEP_nrcs_gully_test6",
                  "sca":r"\\abe-cylo\depdev\DEP_nrcs_gully_test6",
                  "spi":r"\\abe-cylo\depdev\DEP_nrcs_gully_test6"}


# ["gord","gord_change","mod_spi","sca","spi"]
ti_name_dir_dict={"gord":r"DEP_Flowpaths\HUC12_GridOrder_mnmx18",
                  "gord_change":r"DEP_Flowpaths\HUC12_GridOrder_mnmx18",
                  "mod_spi":r"Gully_Outputs\mod_spi_mnmx18",
                  "sca":r"Gully_Outputs\contrib_area_mnmx18",
                  "spi":r"Gully_Outputs\spi_mnmx18"}

ti_name_file_suffix_dict={"gord":"gord",
                          "gord_change":"gord",
                          "mod_spi":"mod_strm_pwr",
                          "sca":"spec_con_area",
                          "spi":"stream_power"}


ti_raster_filename=f"{ti_name_file_suffix_dict[ti_name]}_{resolution}m_{huc_12}.tif"

local_dir_path=os.path.join(os.path.join(base_dir,ti_name_dir_dict[ti_name]),huc_8)
remote_dir_path=os.path.join(os.path.join(remote_base_dir,ti_name_dir_dict[ti_name]),huc_8)

ti_raster_path=os.path.join(local_dir_path,ti_raster_filename)

if not os.path.isfile(ti_raster_path):
    print(f"Raster path {ti_raster_path} doesn't exist, copying from depdev...")
    if not os.path.isdir(local_dir_path):
        print(f"Local dir {local_dir_path} doesn't exist, creating...")
        os.makedirs(local_dir_path)

    for source_file in os.listdir(remote_dir_path):
        source_item_path = os.path.join(remote_dir_path, source_file)
        if os.path.isfile(source_item_path):
            shutil.copy2(source_item_path, local_dir_path)
            print(f"Found: {source_file},\rcopying...")
