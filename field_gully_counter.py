#%%
import arcpy
import os
import sys
import shutil
import pandas as pd
import errno
import traceback as tb
sys.path.append(r"C:\git_repos\tsklenar\dep_utilities")
import tim_utils
from tim_utils import read_a_pickle,write_dict_pickle,write_list_pickle

arcpy.env.overwriteOutput=True
#%%

huc_12=sys.argv[1]
huc_8=huc_12[:8]
"""Make a raster with a given TI threshold"""
# print("step 1")
base_dir=r"E:\DEP_nrcs_gully_test6"
remote_base_dir=r"\\abe-cylo\depdev\DEP_nrcs_gully_test6"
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

scenario_string="_lower_gord_3m_buffer"#"_3m_buffer"#"_lower_gord"#""#
scenario_name=f"gullylines_success{scenario_string}"#_testing"

if "lower_gord" in scenario_string:
    ti_names=["gord","gord_change"]#["gord","gord_change","mod_spi","sca","spi"]#
else:
    ti_names=["gord","gord_change","mod_spi","sca","spi"]


resolutions=[1,2,3]
snap_distances=[3,6,9]
calibration_levels=["full_domain","state","mlra_id","huc_12"]
failures=0

#%%
"""Use the traced gullylines features as a check.  Select all fields that have gullylines in them, extract the ti cells 
for the field boundaries, turn the ti cells into an unsimplified polygon, do a spatial join with the full gullylines 
keeping only common features, compare the joined gullylines (the ones that overlapped the threshold zone at least once)
to the full set on a field by field basis.  This gives a count of total fields with gullies, a ratio of total gullies 
that are found via line overlap with TI zones vs the total number in the huc12, a total count of fields where the ti
would find at least one gully (successes) and a total count of fields where the ti would fail to find one (failures)"""

###ADD PATH NAMES

gdb_name=f"NRCS_Gulley_{huc_12}.gdb"
gdb_path=os.path.join(os.path.join(base_dir,"NRCS"),gdb_name)

proc_gdb_name=f"{huc_12}_proc_dir.gdb"

proc_dir_path=os.path.join(base_dir,f"LOO_proc{scenario_string}")

if not os.path.isdir(proc_dir_path):
    os.makedirs(proc_dir_path)

proc_gdb_path=os.path.join(proc_dir_path,proc_gdb_name)

if not arcpy.Exists(proc_gdb_path):
    print(f"{proc_gdb_path} doesn't exist")
    arcpy.management.CreateFileGDB(proc_dir_path,proc_gdb_name)


arcpy.env.workspace="memory"#proc_gdb_path#


huc_12_field_boundaries=f"FB{huc_12}"
huc_12_gullylines=f"GullyLines_{huc_12}"

# print("Finding acpf files...")
try:    
    with arcpy.EnvManager(workspace=gdb_path):
        
        if not arcpy.Exists(huc_12_gullylines):
            huc_12_gullylines=f"GullyLines_{huc_12}_noQC"
            if not arcpy.Exists(huc_12_gullylines):
                huc_12_gullylines=f"GullyLines_{huc_12}_NoJoin"
                if not arcpy.Exists(huc_12_gullylines):

                    raise FileNotFoundError(errno.ENOENT, os.strerror(errno.ENOENT), huc_12_gullylines)
        arcpy.management.CopyFeatures(huc_12_gullylines,rf"memory\{huc_12_gullylines}")
        
    """first check the 2024 acpf, then 2024 acpf tools, then fall back to david's files"""
    
    dep_cylo_path=rf"\\abe-cylo\dep\DEP\Man_Data_ACPF\dep_ACPF2024\{huc_8}\idepACPF{huc_12}.gdb\{huc_12_field_boundaries}"
    if not arcpy.Exists(dep_cylo_path):    
        dep_cylo_path=rf"\\abe-cylo\dep\DEP\Man_Data_ACPF\dep_ACPF2024_ACPFtools\{huc_8}\acpf{huc_12}.gdb\{huc_12_field_boundaries}"
        if not arcpy.Exists(dep_cylo_path):
            with arcpy.EnvManager(workspace=gdb_path):
                if not arcpy.Exists(huc_12_field_boundaries):
                    raise FileNotFoundError(errno.ENOENT, os.strerror(errno.ENOENT), os.path.join(gdb_path,huc_12_field_boundaries))
                else:
                    arcpy.management.CopyFeatures(huc_12_field_boundaries,rf"memory\{huc_12_field_boundaries}")#os.path.join(os.path.join(proc_dir_path,proc_gdb_path),huc_12_field_boundaries))
                    print(f"Field boundaries for {huc_12} from david's files")
            
        else:
            arcpy.management.CopyFeatures(dep_cylo_path,rf"memory\{huc_12_field_boundaries}")
            print(f"Field boundaries for {huc_12} from cylo acpf 2024 acpf tools")
        
    else:
        arcpy.management.CopyFeatures(dep_cylo_path,rf"memory\{huc_12_field_boundaries}")
        print(f"Field boundaries for {huc_12} from cylo acpf 2024")
    
    # print("begining analysis...")
    """identify fields with gullies present"""
    field_boundaries_with_gullylines=arcpy.analysis.SpatialJoin(target_features=huc_12_field_boundaries,join_features=huc_12_gullylines,out_feature_class="current_huc_12_gully_fields",join_operation="JOIN_ONE_TO_ONE",join_type="KEEP_COMMON")
    # with arcpy.EnvManager(workspace=proc_gdb_path):
    #     arcpy.management.CopyFeatures(field_boundaries_with_gullylines,"current_huc_12_gully_fields")
    """calculate the area of the farms with gullies present"""
    total_farm_area=0
    for each_field_area in arcpy.da.SearchCursor(field_boundaries_with_gullylines,["SHAPE@AREA"]):
        total_farm_area+=each_field_area[0]
    
    """Basic huc12 info copying done, move on to TI data copying, thresholding, and analysis (full extent and by-field)"""

    loop_count=0 
    previous_thresh_val=None
    previous_res=None
    previous_ti=None                                                           
    for resolution in resolutions:
        for snap_distance in snap_distances:
            for ti_name in ti_names:
                for calibration_level in calibration_levels:
                    print(f"Starting {huc_12}|{resolution}|{snap_distance}|{ti_name}|{calibration_level}")
                    # print("Checking for TI raster...")    
                    ti_raster_filename=f"{ti_name_file_suffix_dict[ti_name]}_{resolution}m_{huc_12}.tif"
                    ti_raster_split=ti_raster_filename.split(".")
                    ti_raster_memory_name=ti_raster_split[0]
                    # ti_dir=ti_name_dir_dict[ti_name]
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
                                print(f"Found: {source_file}")
                    else:
                        print("Local copy of TI found.")

                    # arcpy.env.snapRaster=ti_raster_path
                    # arcpy.env.cellSize=ti_raster_path

                    ti_raster=rf'memory\{ti_raster_memory_name}'
                    arcpy.management.CopyRaster(ti_raster_path,ti_raster)
                    arcpy.env.snapRaster=ti_raster
                    arcpy.env.cellSize=ti_raster

                    # print("Finding threshold values...")                    
                    threshold_df=pd.read_pickle(r"e:\DEP_nrcs_gully_test6\leave_one_out\all_threshold_values_df.pkl")
                    ti_threshold_row=threshold_df[(threshold_df.huc_12==huc_12)&
                                                (threshold_df.res==resolution)&
                                                (threshold_df.snap_dist==snap_distance)&
                                                (threshold_df.calibration_scale==calibration_level)&
                                                (threshold_df.ti_name==ti_name)]
                    
                    # print(f"thresh row shape: {ti_threshold_row.shape}")
                    # print(f"Found row:\n{ti_threshold_row}")
                    """check that the combination of parameters is unique"""
                    if ti_threshold_row.shape[0] != 1:
                        failures+=1
                    ti_threshold_value=ti_threshold_row["threshold_value"].squeeze()#5#6#1699.976127
                    # print(f"Squeezed threshold value: {ti_threshold_value}")

                    """apply correction for one-lower analysis of gord & gord change threshold"""
                    if ("lower_gord" in scenario_string)&(ti_name in ["gord","gord_change"]):
                        ti_threshold_value=ti_threshold_value-1
                    # else:
                    #     print("lower gord threshold conditional messed up")
                    # print(f"{huc_12}, {resolution}, {snap_distance}, {ti_name}, {calibration_level}, thresh ti val: "+str(ti_threshold_value))
                    """check if the TI+threshold+resolution combination is the same to prevent unnecessary reprocessing"""
                    if not (ti_threshold_value==previous_thresh_val)&(resolution==previous_res)&(ti_name==previous_ti):
                        # print("New TI & res combo, calculating...")
                        # print("FBs to raster...")
                        """make a raster of fields with gullylines in them that lines up with the TI raster
                        and contains a unique field ID number (actually the oid from the field boundary feature
                        since field ids are stored with non-numerical characters and would require extra processing to 
                        use in the raster below)"""
                        
                        fb_id_raster=arcpy.conversion.PolygonToRaster(field_boundaries_with_gullylines,"TARGET_FID","fb_id_raster")
                        # print("TI threshold raster...")
                        """Pull out the areas of ti pixels that are at or above the threshold value, using the field boundary OID
                        as the value for the pixels, thus keeping the area and the associated field linked"""
                        ti_threshold_raster=arcpy.sa.Con(arcpy.Raster(ti_raster)>=ti_threshold_value,fb_id_raster)
                        """Convert the threshold area raster to a polygon with the threshold area shape and field OID stored,
                        buffer if called for in the current run, and look for intersection with gullylines"""
                        field_ti_ftr=arcpy.conversion.RasterToPolygon(ti_threshold_raster,"huc_12_ti_fields_feature","NO_SIMPLIFY","Value","MULTIPLE_OUTER_PART")
                        

                        if "buffer" in scenario_string:
                            """with a buffer"""
                            buffer_ftr=arcpy.analysis.Buffer(field_ti_ftr,"huc_12_ti_w_buffer_fields_ftr",3)
                            field_ti_ftr=buffer_ftr
                            # with arcpy.EnvManager(workspace=proc_gdb_path):
                            #     arcpy.management.CopyFeatures(buffer_ftr,"huc_12_ti_w_buffer_fields_raster")  
                            # # arcpy.management.CalculateGeometryAttributes(field_ti_w_buffer_ftr,["ti_area","AREA"])
                            huc_12_found_gullies=arcpy.analysis.SpatialJoin(target_features=huc_12_gullylines,join_features=field_ti_ftr,out_feature_class=f"huc_12_overlapped_gullies",join_operation="JOIN_ONE_TO_ONE",join_type="KEEP_COMMON")

                        elif (scenario_string == "") or ("lower_gord" in scenario_string):    
                            """no buffer and one lower gord & gord change""" 
                            # print("Found gullies feature...")
                            huc_12_found_gullies=arcpy.analysis.SpatialJoin(target_features=huc_12_gullylines,join_features=field_ti_ftr,out_feature_class=f"huc_12_overlapped_gullies",join_operation="JOIN_ONE_TO_ONE",join_type="KEEP_COMMON")
                        else:
                            print("scenario string issue preventing ti & gullylines spatial join")
                        # with arcpy.EnvManager(workspace=proc_gdb_path):
                        #     arcpy.management.CopyFeatures(field_ti_ftr,"huc_12_ti_fields_raster")                       
                        #     arcpy.management.CopyFeatures(huc_12_found_gullies,"huc_12_overlapped_gullies")
                        # huc_12_found_gullies=arcpy.analysis.SpatialJoin(target_features=huc_12_gullylines,join_features=field_ti_ftr,out_feature_class=f"huc_12_overlapped_gullies",join_operation="JOIN_ONE_TO_ONE",join_type="KEEP_COMMON")
                        
                        
                        """Use getcount to track relevant parameters"""
                        # print("step 3")
                        # print("Couning totals...")
                        total_gullies=arcpy.management.GetCount(huc_12_gullylines)
                        found_gullies=arcpy.management.GetCount(huc_12_found_gullies)
                        total_farms=arcpy.management.GetCount(field_boundaries_with_gullylines)
                        total_gullies_count=int(total_gullies[0])
                        found_gullies_count=int(found_gullies[0])
                        total_farms_count=int(total_farms[0])
                        successes=0
                        # total_farm_area=0
                        total_ti_area=0

                        """Find and add up all the total TI area for the huc, i.e. 'how much are we looking at?'"""
                        for each_ti_area in arcpy.da.SearchCursor(field_ti_ftr,["gridcode","SHAPE@AREA"]):
                            ti_field_id=each_ti_area[0]
                            ti_area=each_ti_area[1]
                            total_ti_area+=ti_area
                        
                        """repeat the process, but on a field by field basis, counting a field as a success if it contains
                        any gullylines and at least one gullyline in the field intersects with the area identified by the
                        current combination of factors"""
                        # print("Starting by field counting...")
                        for each_field_boundary in arcpy.da.SearchCursor(field_boundaries_with_gullylines,["TARGET_FID"]):  # ["Join_Count","TARGET_FID","SHAPE@AREA"]):
                            
                            field_id=each_field_boundary[0]
                            
                            """improved select version (1h32m)"""
                            select_clause=f'"gridcode" = {field_id}'
                            
                            # """unique names for saving to proc gdb to debug"""
                            # ti_area_name=f"ti_area_fb_{field_id}_{resolution}_{snap_distance}_{ti_name}"
                            # overlapped_gullies_name=f"overlapped_tis_{field_id}_{resolution}_{snap_distance}_{ti_name}"
                            
                            ti_area_name="cur_ti_area"
                            overlapped_gullies_name="cur_overlapped_gullies"
                            cur_field_ti_area=arcpy.analysis.Select(field_ti_ftr,ti_area_name,select_clause)
                            
                            # print(f"Joining TI areas to field {field_id}")
                            found_gullies=arcpy.analysis.SpatialJoin(target_features=huc_12_gullylines,join_features=cur_field_ti_area,
                                                                     out_feature_class=overlapped_gullies_name,
                                                                     join_operation="JOIN_ONE_TO_ONE",join_type="KEEP_COMMON")
                            
                            # """copy to processing directory for debugging purposes"""
                            # arcpy.management.CopyFeatures(cur_field_ti_area,os.path.join(proc_gdb_path,ti_area_name))
                            # arcpy.management.CopyFeatures(found_gullies,os.path.join(proc_gdb_path,overlapped_gullies_name))
                            
                            count_obj=arcpy.management.GetCount(found_gullies)
                            current_found_gullies_number=int(count_obj[0])
                            

                            # print(f"Found gullies in current field: {current_found_gullies_number}")
                            # print(f"Total gullies join count for field: {gully_lines_count}")
                            # found_gullies_check_by_field_count += current_found_gullies_number
                            if current_found_gullies_number > 0:
                                # print(f"Adding to successes...")
                                successes+=1
                            # elif current_found_gullies_number == 0:
                            #     failures+=1

                        # print("step 6")
                        # total_success_ratio=found_gullies_count/total_gullies_count
                        # farm_success_ratio=successes/total_farms_count
                        """store the results in a dictionary for easy translation to pandas df, and later concat & export"""
                        count_results={"total_field_area":[total_farm_area],"total_ti_area":[total_ti_area],"total_fields":[total_farms_count],"field_successes":[successes],
                                    "total_gullies":[total_gullies_count],"found_gullies":[found_gullies_count],
                                    "huc_12":[huc_12],"res":[resolution],"snap_dist":[snap_distance],
                                        "ti_name": [ti_name],"calibration_scale":[calibration_level]}
                        count_df=pd.DataFrame.from_dict(count_results)
                        # print(type(ti_threshold_row))
                        # print(ti_threshold_row)
                        # print(type(count_df))
                        # print(count_df)
                    else:
                        # print("TI value repeated, updating results and copying...")
                        count_df["calibration_scale"]=[calibration_level]
                        count_df["snap_dist"]=[snap_distance]
                        # print(count_results)

                    # print("Merging and calculating results for current combination...")
                    """by merging with the row this keeps the threshold value as a column"""    
                    current_results_df=ti_threshold_row.merge(count_df,on=["huc_12","res","snap_dist","ti_name","calibration_scale"],how="left")#pd.concat([ti_threshold_row,count_df],axis=1)
                    current_results_df["ti_area_ratio"]=current_results_df.total_ti_area/current_results_df.total_field_area
                    current_results_df["gully_success_ratio"]=current_results_df.found_gullies/current_results_df.total_gullies
                    current_results_df["by_farm_success_ratio"]=current_results_df.field_successes/current_results_df.total_fields
                    
                    # print(f"Current results:\n{current_results_df}")
                    # print(f"Total gullies counted by field: {total_gullies_check_by_field_join_count}")
                    # print(f"Total gullies counted across huc: {total_gullies_count}")
                    # print(f"Found gullies counted by field: {found_gullies_check_by_field_count}")
                    # print(f"Found gullies counted across huc: {found_gullies_count}")
                    
                    # print(f"Adding current to full results...")
                    if loop_count==0:
                        full_huc_12_results=current_results_df
                    else:
                        full_huc_12_results=pd.concat([full_huc_12_results,current_results_df],ignore_index=True)
                        # if loop_count==4:
                        #     res_df_path=os.path.join(proc_dir_path,f"gullylines_success_{huc_12}.pkl")
                        #     res_csv_path=os.path.join(proc_dir_path,f"gullylines_success_{huc_12}.csv")
                        #     full_huc_12_results.to_pickle(res_df_path)
                        #     full_huc_12_results.to_csv(res_csv_path)

                    # write_dict_pickle(count_results,os.path.join(base_dir,"test_results.pkl"))
                    loop_count+=1
                    previous_ti=ti_name
                    previous_res=resolution
                    previous_thresh_val=ti_threshold_value

    if "lower_gord" in scenario_string:
        full_huc_12_results["threshold_value"]=full_huc_12_results.threshold_value-1
    
    res_df_path=os.path.join(proc_dir_path,f"{scenario_name}_{huc_12}.pkl")
    res_csv_path=os.path.join(proc_dir_path,f"{scenario_name}_{huc_12}.csv")
    # print("Writing full output files...")
    full_huc_12_results.to_pickle(res_df_path)
    full_huc_12_results.to_csv(res_csv_path)
    # print(f"failures on hucfailures)
    
except Exception as e:
    tb_str=''.join(tb.format_exception(None, e, e.__traceback__))
        # print(type(tb_str))
    print(tb_str)
    print(f"an error occured on {huc_12}")