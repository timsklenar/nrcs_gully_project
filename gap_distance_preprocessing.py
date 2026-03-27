#%%
import arcpy
# import multiprocessing as mp
# import math
import sys
import os
from os.path import join as opj
import platform
import datetime
import pickle
import arcpy.management
import time
import traceback as tb
import arcpy.sa

sys.path.insert(0, os.path.abspath(r"C:\git_repos\tsklenar\dep_utilities"))
import tim_utils
from tim_utils import PathsDictionaryMaker,PrintRasterDepth 

# tim_utils.check_m_drive()

# if not os.path.isdir('M:\\DEP'):

#     cmd = "net use M: \\\\el3321-03.ae.iastate.edu\\M$"

#     os.system(cmd)


# connect to netid
# netid = os.getlogin()
# if netid == 'bkgelder':
#     sys.path.append(opj('C:\\Users', netid, 'Box\\Data_Sharing\\Scripts\\basics'))
# else:
#     sys.path.append(opj('C:\\Users', netid, 'Box\\Scripts\\basics'))

# import dem_functions2

# def PathsDictionaryMaker(resolution,huc12,projection_WKID,ACPFyear="2021",interpType = "mnmx18",versioning_string="nrcs_gully_test6"):

#     nowYmd = datetime.datetime.strftime(datetime.datetime.now(), '%Y_%m_%d_%H_%M_%S')

#     locDict = dem_functions2.loadVariablesDict(platform.node(), ACPFyear, huc12, projection_WKID, interpType,
#                                     int(resolution), nowYmd)
    
#     locDictVer = dem_functions2.loadVariablesDict(platform.node(), ACPFyear, huc12, projection_WKID, interpType,
#                                         int(resolution), nowYmd, versioning_string)
#     return(locDict,locDictVer)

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
        print(f'Done writing dictionary into a binary file at: {file_path}')

arcpy.CheckOutExtension("spatial")
arcpy.env.overwriteOutput = True

run_info=sys.argv

for each in sys.argv:
    if "jupyter" in each:
        run_info=[sys.argv[0]]

# print(f"run_info is {run_info}")


# start_time=datetime.datetime.now()
# start_time_string=datetime.datetime.strftime(start_time, '%Y_%m_%d_%H_%M_%S')




#optional_parameters= [4,0.25,1985,"TOTAL"]
if len(run_info) == 1:
    # print("running from terminal")
    pass

elif len(run_info) == 5:
    # print("Running from another python script")
    pass

else:
    print("Wrong number of sys.arv values")

# #testing a failed one
# run_info =['gap_distance_preprocessing.py', '3', '26914', '102701010202', '9']# ['gap_distance_preprocessing.py','3', '26914', '110300170302', '9']

# def WatershedWorker(flow_direction_raster,point_feature,temp_ws_feature_name,full_points_feature,unique_id,data_manager):
    # arcpy_env=data_manager.get()
    # with arcpy.EnvManager(workspace=arcpy_env):
    #     temp_ws=arcpy.sa.Watershed(flow_direction_raster,point_feature,"grid_code")
    #     arcpy.conversion.RasterToPolygon(temp_ws, temp_ws_feature_name, "NO_SIMPLIFY", "VALUE", "MULTIPLE_OUTER_PART")
    #     arcpy.analysis.SummarizeWithin(temp_ws_feature_name, full_points_feature, f"memory\\points_in_{unique_id}")
    #     # with arcpy.EnvManager(workspace="memory"):
    #     with arcpy.da.SearchCursor(temp_ws_feature_name,"Point_Count") as counts:
    #                 for count in counts:
    #                     if count[0] > 1:
    #                         arcpy.management.Delete(temp_ws_feature_name)
    
# def PrintRasterDepth(rasterpath):
#     depthResult = arcpy.GetRasterProperties_management(rasterpath, "VALUETYPE")
#     #Get the elevation standard deviation value from geoprocessing result object
#     pixeltype = depthResult.getOutput(0)
#     print(f"Pixel type number = {pixeltype} for raster {rasterpath}")

#%%

def GapDistancePreprocessing(parameters):
    
    # if __name__ == '__main__':
        # print(parameters)

    resolution=parameters[0]
    projection_WKID=parameters[1]
    huc12=parameters[2]
    snap_radius=int(parameters[3])
    
    memory_name_prefix=f"r{resolution}_p{projection_WKID}_h{huc12}_s{snap_radius}m"


    locDict,locDictVer=PathsDictionaryMaker(resolution,huc12,projection_WKID)

    # d8_slope_path = locDictVer["tau_slope"].replace('M:','D:')
    flow_direction_path = locDictVer["ag_fd"]
    flow_accumulation_path = locDictVer["ag_fa"]
    # planform_curvature_path = locDictVer["ag_plan_crv"].replace('M:','D:')
    # grid_order_old_path = locDictVer["GordRaster"].replace('M:','D:')
    # go_base_split=os.path.basename(grid_order_old_path).split("_")
    # grid_order_path = os.path.join(os.path.dirname(grid_order_old_path),go_base_split[0]+f"_{resolution}m_"+go_base_split[1])
    # grid_order_change_path = grid_order_path.replace(".tif","_first_flowpath_cells.tif")
    # flow_accumulation_fill_difference_path = flow_accumulation_path.replace(".tif","_fill_diff.tif")
    huc8=huc12[:8]
    processing_directory_path=opj(locDictVer["gully_processing"],"gap_dist_processing",huc8)
    # =opj(opj(locDictVer["acpfBase"],"gap_dist_processing"),huc12[:8]).replace("D:\\","E:\\")
    # print(f"Processing in {processing_directory_path}")

    gdb_name=f"{huc12}_{resolution}m_res_{snap_radius}m_snap.gdb"
    
    processing_gdb=os.path.join(processing_directory_path,gdb_name)
    
    if not os.path.exists(processing_directory_path):
        os.makedirs(processing_directory_path)
        arcpy.management.CreateFileGDB(processing_directory_path, gdb_name)

    elif not os.path.exists(processing_gdb):
        arcpy.management.CreateFileGDB(processing_directory_path, gdb_name)

    # prerun_tif_path=opj(processing_directory_path,f"valid_prediction_area_raster_{resolution}m_{projection_WKID}_{huc12}_{snap_radius}m.tif")
    # if os.path.exists(prerun_tif_path):
    #     temp_mosaic_raster=arcpy.Raster(prerun_tif_path)
    #     null_mosaic_raster=arcpy.sa.SetNull(temp_mosaic_raster,temp_mosaic_raster,"VALUE = 0")
    #     null_mosaic_raster.save(prerun_tif_path)
    #     print(f"tif already exists for {parameters}, moving on")
    
    #set workspace and scratch to processing geodatabase
    # else:
    arcpy.env.workspace=processing_gdb
    arcpy.env.scratchWorkspace="memory\\"

    
    # observed_ephemeral_gully_heads_gdb_name = os.path.dirname(locDict["nrcs_gullies"])#"M:\\DEP\\Man_Data_Other\\Gully_data\\NRCS\\NRCS_Gulley_" + huc12 + ".gdb"
    observed_ephemeral_gully_heads_gdb_name = rf"\\abe-cylo\Cylo-tsklenar\DEP\Man_Data_Other\Gully_data\NRCS\NRCS_Gulley_{huc12}.gdb" #observed_ephemeral_gully_heads_gdb_name.replace(r"M:\\",r"\\abe-cylo\Cylo-tsklenar")
    # print(observed_ephemeral_gully_heads_gdb_name)
    # joined_name="GullyHeads_" + huc12 + "_Joined" #"""need the name maker dictionary version of this"""   
    normal_name=os.path.basename(locDict["nrcs_gullies"])
    # print(normal_name)

    EG_heads=f"memory\\{memory_name_prefix}_eg_heads_reprojection"
    
    with arcpy.EnvManager(workspace=observed_ephemeral_gully_heads_gdb_name):
        # if arcpy.Exists(joined_name):
        #     # print("_joined name exists")
        #     raw_EG_heads= os.path.join(observed_ephemeral_gully_heads_gdb_name,joined_name)
        # else:
        #     # print("_joined name doesn't exist")
        #     raw_EG_heads= os.path.join(observed_ephemeral_gully_heads_gdb_name,normal_name)
        # print("reprojecting...")

        if arcpy.Exists(opj(observed_ephemeral_gully_heads_gdb_name,normal_name)):
            
            while not arcpy.TestSchemaLock(opj(observed_ephemeral_gully_heads_gdb_name,normal_name)):
                print(f"{observed_ephemeral_gully_heads_gdb_name}, {normal_name} schemalock not availible, sleeping for a bit")
                time.sleep(5)
            raw_EG_heads= os.path.join(observed_ephemeral_gully_heads_gdb_name,normal_name)  
            eg_head_copy=opj("memory",f"{memory_name_prefix}_{normal_name}")
            arcpy.management.CopyFeatures(raw_EG_heads,eg_head_copy)    
        else:
            raise Exception(f"gully name {normal_name} wrong on huc {huc12}, gdb name {observed_ephemeral_gully_heads_gdb_name}")
        
    arcpy.Project_management(eg_head_copy, EG_heads, projection_WKID)

    

        
    
    #add a field for an integer version of the flowpath ID so it can persist through being turned into a raster and back (rasters don'e accept text values)
    # print("making integer...")
    arcpy.AddField_management(EG_heads,"unique_flowpath_number","LONG")
    
    fields=arcpy.ListFields(EG_heads)
    
    # if "Path_ID" in fields:
    #     flowpath_IDs=["Path_ID","unique_flowpath_number"]
    # elif "Name" in fields:
    #     flowpath_IDs=["Name","unique_flowpath_number"]
    # else:
    #     print("wrong selection field name for gully heads")

    
    for field in fields:
        if "Path_ID" in field.name:
            flowpath_IDs=["Path_ID","unique_flowpath_number"]
        elif "Name" in field.name:
            flowpath_IDs=["Name","unique_flowpath_number"]

    if len(flowpath_IDs) != 2:
        print("wrong selection field name for gully heads")

    unique_id_list=[]

    #calculate the raster ID integers
    with arcpy.da.UpdateCursor(EG_heads,flowpath_IDs) as cursor:
        for row in cursor:
            path_ID=row[0]
            # print(path_ID)
            path_split=path_ID.split("_")
            # print(path_split)
            path_as_number= int(path_split[1])*10000+int(path_split[0])
            # print(path_as_number)
            
            # if int(path_split[1])<10:
            #     path_as_number= float(path_split[0]) + float(path_split[1])/10
            # elif int(path_split[1])>=10:
            #     path_as_number= float(path_split[0]) + float(path_split[1])/100
            # else:
            #     raise Exception("something went wrong with the gully head number")
            # # print(path_as_number)
            
            row[1]=path_as_number

            cursor.updateRow(row)
            unique_id_list.append(str(path_as_number))

    flow_accumulation=arcpy.Raster(flow_accumulation_path)
    
    snapped_EG_feature=f"memory\\{memory_name_prefix}_snapped_eg_feature"
    snapped_gully_heads_raster=arcpy.sa.SnapPourPoint(EG_heads,flow_accumulation,snap_radius,"unique_flowpath_number")

    # PrintRasterDepth(snapped_gully_heads_raster)
    # snapped_gully_heads_raster.save(opj(processing_gdb,f"pour_points_{snap_radius}m_snap"))
    # print(snapped_EG_raster_name)
    # snapped_gully_heads_raster.save(snapped_EG_raster_name)
    arcpy.RasterToPoint_conversion(snapped_gully_heads_raster,snapped_EG_feature,"VALUE")

    points_path=opj(processing_gdb,f"snapped_gullies_feature_{huc12}_{resolution}m_res_{snap_radius}m_snap")
    arcpy.management.CopyFeatures(snapped_EG_feature,points_path)

    #change the default grid_code field name back to the original field name
    arcpy.management.AlterField(points_path,"grid_code","unique_flowpath_number")
    
    

    # points_name_list=[]




    
    # data_passer=mp.Manager().Queue()
    # with arcpy.EnvManager(workspace="memory"):
    #     proc_env=arcpy.env.workspace
    #     data_passer.put(proc_env)

    skip_list=[]
    merged_list=[]
    pixel_32_flag=0

    # unique_id_list=["10626"]
    # print(f"unique id list: {unique_id_list}")



    for unique_id in unique_id_list:
        # print(f"current ID: {unique_id}")
        # temp_point_name=f"memory\\gully_{unique_id}"
        temp_ws_feature_name=f"memory\\{memory_name_prefix}ws_ftr_{unique_id}"
        # current_gully_selection_string=f''
        temp_point=arcpy.sa.Con((snapped_gully_heads_raster==int(unique_id)),int(unique_id))
        # print(f"unique_id = {unique_id}")
        # PrintRasterDepth(temp_point)
        
        null_checker=arcpy.GetRasterProperties_management(temp_point, "ALLNODATA")

        if null_checker.getOutput(0) == "1":
            skip_list.append(unique_id)
            merged_list.append(unique_id)
            #.getOutput(0))
        # if null_checker.getOutput(0) == True:
            # print(f"all null on {unique_id}")
        # temp_point.save(opj(processing_gdb,f"gulley_head_{unique_id}"))
        # arcpy.analysis.Select(snapped_EG_feature,temp_point_name,current_gully_selection_string)            
        # data_passer.put(current_select)
        # points_name_list.append([temp_point_name,temp_ws_feature_name])
        else:    
            temp_ws=arcpy.sa.Watershed(flow_direction_path,temp_point,"VALUE")
            # PrintRasterDepth(temp_ws)
            arcpy.conversion.RasterToPolygon(temp_ws, temp_ws_feature_name, "NO_SIMPLIFY", "VALUE", "MULTIPLE_OUTER_PART")
            
            point_count_feature=f"memory\\{memory_name_prefix}ptsin_{unique_id}"
            arcpy.analysis.SummarizeWithin(temp_ws_feature_name, snapped_EG_feature, point_count_feature)
            # with arcpy.EnvManager(workspace="memory"):

            # fields=arcpy.ListFields(point_count_feature)
            # for field in fields:
            #      print(f"{field.name} is {field.type} type")
            with arcpy.da.SearchCursor(point_count_feature,["Point_Count","gridcode"]) as counts:
                for count in counts:
                    
                    if count[0] > 1:
                        # print(f"point count feature in skiplist: {point_count_feature}")
                        # for search_return in count:
                        #     print(search_return)
                        skip_list.append(count[1])
                    else:
                        current_downstream_flowpath=arcpy.sa.OptimalPathAsRaster(in_destination_data=temp_point, in_distance_accumulation_raster=flow_accumulation, in_back_direction_raster=flow_direction_path)
                        downstream_flowpath_with_id=arcpy.sa.Con(current_downstream_flowpath,int(unique_id))#,'',"VALUE > 0")
                        # pixel_type_str="32_BIT_UNSIGNED"
                        # PrintRasterDepth(current_downstream_flowpath)
                        # PrintRasterDepth(downstream_flowpath_with_id)
                        arcpy.MosaicToNewRaster_management(input_rasters=[downstream_flowpath_with_id,temp_ws],output_location="memory\\",
                                                        raster_dataset_name_with_extension=f"{memory_name_prefix}cr_{unique_id}",
                                                        pixel_type="32_BIT_UNSIGNED", number_of_bands=1, mosaic_method="MAXIMUM")
                    
                        # arcpy.MosaicToNewRaster_management(input_rasters=[downstream_flowpath_with_id,temp_ws], output_location=processing_gdb, raster_dataset_name_with_extension=f"{memory_name_prefix}cr_{unique_id}", pixel_type=pixel_type_str, number_of_bands=1, mosaic_method="MAXIMUM")
                        # ras_checker=arcpy.Raster(opj("memory",f"{memory_name_prefix}cr_{unique_id}")))
                        # print(ras_checker.catalogPath)
                        # print(ras_checker.)
                        
                        # upstream_watershed=arcpy.sa.Con(temp_ws,int(unique_id),0)
                        
                        # combined_raster=arcpy.sa.Con((downstream_flowpath_with_id > 0) | (upstream_watershed > 0), int(unique_id))
                        # # combined_raster.save(opj(processing_gdb,f"combined_raster_{}"))
                        # arcpy.management.CopyRaster(combined_raster,f"memory\\combined_raster_{unique_id}")


    if len(merged_list)!=0:
        # print(f"merged list: {merged_list}")
        # skip_list_backup=skip_list
        write_list_pickle(merged_list,opj(processing_directory_path,f"merged_list_{huc12}_{resolution}m_res_{snap_radius}m_snap"))
    
    if len(skip_list)!=0:
        # print(f"skip list: {skip_list}")
        skip_list_backup=skip_list
        write_list_pickle(skip_list_backup,opj(processing_directory_path,f"skip_list_{huc12}_{resolution}m_res_{snap_radius}m_snap"))

    with arcpy.EnvManager(workspace="memory"):
        # # print(f"{parameters} skip list in with after pickle: {skip_list}")
        # print(f"{parameters} skip list backup in with after pickle: {skip_list_backup}")
        # print(arcpy.ListRasters("*cr_*"))
        ws_rasters_list=arcpy.ListRasters(f"{memory_name_prefix}cr_*")
        # print(f"rasters list: {ws_rasters_list}")
    # print(f"all rasters: {ws_rasters_list}")


    mosaic_rasters_list=[]
    exclusion_string_list=[]
    for each_exclusion in skip_list:
        skip_string=f"_{each_exclusion}"
        exclusion_string_list.append(skip_string)
    for each_ws_ras in ws_rasters_list:
        exclusion_flag=False
        for each_string in exclusion_string_list:
            if each_string in each_ws_ras:
                exclusion_flag=True
        if exclusion_flag==False:
            mosaic_rasters_list.append(f"memory\\{each_ws_ras}")
        

    # mosaic_rasters_list=[f"memory\\{raster}" for raster in ws_rasters_list if not any(f"_{str(exclusion_number)}" in raster for exclusion_number in skip_list)]
    # print(f"rasters to mosaic: {mosaic_rasters_list}")
    # print(mosaic_rasters_list)
    # pixel_type_str="32_BIT_UNSIGNED"
    #[arcpy.Raster(raster) for raster in mosaic_rasters_list]
    arcpy.MosaicToNewRaster_management(input_rasters=list(mosaic_rasters_list),output_location="memory\\",
                                       raster_dataset_name_with_extension=f"{memory_name_prefix}temp_mosaic",
                                       pixel_type="32_BIT_UNSIGNED",number_of_bands=1,mosaic_method="MAXIMUM")

    # temp_mosaic_raster=arcpy.Raster(opj(processing_directory_path,f"{memory_name_prefix}temp_mosaic.tif"))
    temp_mosaic_raster=arcpy.Raster(opj("memory",f"{memory_name_prefix}temp_mosaic"))
    null_mosaic_raster=arcpy.sa.SetNull(temp_mosaic_raster,temp_mosaic_raster,"VALUE = 0")
    null_mosaic_raster.save(opj(processing_directory_path,f"valid_prediction_area_raster_{resolution}m_{projection_WKID}_{huc12}_{snap_radius}m.tif"))
    # arcpy.MosaicToNewRaster_management(input_rasters=mosaic_rasters_list, output_location= processing_directory_path, 
    #                                    raster_dataset_name_with_extension=f"valid_prediction_area_raster_{resolution}m_{projection_WKID}_{huc12}_{snap_radius}m.tif", pixel_type=pixel_type_str, number_of_bands=1)

    # next(arcpy.da.Walk("InMemoryDB\GPProMemoryWorkspace"))

    with arcpy.EnvManager(workspace="memory"):
        r_del=arcpy.ListRasters(f"*{memory_name_prefix}*")
    # print(r_del)
        ras_del_list=[f"memory\\{ras_name}" for ras_name in r_del]
    # print(f"ras_del_list: {ras_del_list}")

        f_del=arcpy.ListFeatureClasses(f"*{memory_name_prefix}*")
    # print(f_del)
        ftr_del_list=[f"memory\\{ftr_name}" for ftr_name in f_del]
    # print(ftr_del_list)
    #arcpy.management.Merge(count_features_list,opj(processing_gdb,"upstream_watersheds"))
    # all_features=arcpy.ListFeatureClasses()
    # for feature in all_features:
    #     arcpy.management.Delete(feature)
        # arcpy.management.Delete(opj(processing_directory_path,f'{memory_name_prefix}temp_mosaic.tif'))
    if len(ras_del_list) != 0:
        arcpy.management.Delete(list(ras_del_list))  
    if len(ftr_del_list) != 0:
        arcpy.management.Delete(list(ftr_del_list))    
# with arcpy.EnvManager(workspace="memory"):
#     ws_rasters_list=arcpy.ListRasters("combined_raster_*")
#     print(f"all rasters: {ws_rasters_list}")
    # with arcpy.da.SearchCursor("New Group Layer\\RasterT_SnapPou1","grid_code") as gully_head_list:
    #     for gully_head in gully_head_list:
    #         unique_id_list.append(str(gully_head[0]))

    # print(unique_id_list)

    # def ws_maker_worker(each):
    #     temp_ws_name=f"memory\\watershed_{each}"
    #     temp_ws_feature_name=f"memory\\watershed_feature_{each}"
    #     temp_point_name=f"memory\\gully_{each}"
    #     current_gully_selection_string=f'"grid_code" = {each}'
    #     print(current_gully_selection_string)
        
    # #     fields=arcpy.ListFields("New Group Layer\\RasterT_SnapPou1")
    # #     print(fields.name)
    #     current_gully_head_point=arcpy.analysis.Select("New Group Layer\\RasterT_SnapPou1",temp_point_name,current_gully_selection_string)
        
    #     temp_ws=arcpy.sa.Watershed("New Group Layer\\fd_3m_070801050302.tif",temp_point_name,"grid_code")
    #     arcpy.conversion.RasterToPolygon(temp_ws, temp_ws_feature_name, "NO_SIMPLIFY", "VALUE", "MULTIPLE_OUTER_PART")

    # for each in unique_id_list:
        
    #     temp_ws_name=f"memory\\watershed_{each}"
    #     temp_ws_feature_name=f"memory\\watershed_feature_{each}"
    #     temp_point_name=f"memory\\gully_{each}"
    #     current_gully_selection_string=f'"grid_code" = {each}'
    #     print(current_gully_selection_string)
        
    # #     fields=arcpy.ListFields("New Group Layer\\RasterT_SnapPou1")
    # #     print(fields.name)
    #     current_gully_head_point=arcpy.analysis.Select("New Group Layer\\RasterT_SnapPou1",temp_point_name,current_gully_selection_string)
        
    #     temp_ws=arcpy.sa.Watershed("New Group Layer\\fd_3m_070801050302.tif",temp_point_name,"grid_code")
    #     arcpy.conversion.RasterToPolygon(temp_ws, temp_ws_feature_name, "NO_SIMPLIFY", "VALUE", "MULTIPLE_OUTER_PART")
    #     arcpy.analysis.SummarizeWithin(temp_ws_feature_name, "New Group Layer\\RasterT_SnapPou1", f"memory\\points_in_{each}")

    #     with arcpy.EnvManager(workspace="memory"):
    #         count_features_list=arcpy.ListFeatureClasses("points_in*")
    #         for each in count_features_list:
    #     #         print(each)
    #             with arcpy.da.SearchCursor(each,"Point_Count") as counts:
    #                 for count in counts:
    #                     if count[0] > 1:
    #                         print(each)
    #                         count_features_list.remove(each)
    #                         #                     arcpy.management.Delete(each)
                    
    #         print(count_features_list)
            
    #         arcpy.management.Merge(count_features_list,r"C:\Users\tsklenar\Documents\ArcGIS\Projects\MyProject6\all_ws")   

#%%

# list_of_hucs=[[1, '26914', '110300110307'], [1, '26915', '070801030408'], [1, '26915', '070801050302'], [1, '26915', '070802011102'], [1, '26915','070802050807'], [1, '26915', '071000040910'], [1, '26915', '071000070702'], [1, '26915', '071000080502'], [1, '26915', '071000080602'], [1, '26915', '071000090708'], [1, '26915', '071300100203'], [1, '26915', '102300010607'], [1, '26915', '102300030509'], [1, '26915', '102300031003'], [1, '26915', '102300031403'], [1, '26915', '102300050303'], [1, '26915', '102300070305'], [1, '26915', '102400010302'], [2, '26914', '110300110307'], [2, '26915', '070801030408'], [2, '26915', '070801050302'], [2, '26915', '070802011102'], [2,'26915', '070802050807'], [2, '26915', '071000040910'], [2, '26915', '071000070702'], [2, '26915', '071000080502'], [2, '26915', '071000080602'], [2, '26915', '071000090708'], [2, '26915', '071300100203'], [2, '26915', '102300010607'], [2, '26915', '102300030509'],[2, '26915', '102300031003'], [2, '26915', '102300031403'], [2, '26915', '102300050303'], [2, '26915', '102300070305'], [2, '26915','102400010302'], [3, '26914', '110300110307'], [3, '26915', '070801030408'], [3, '26915', '070801050302'], [3, '26915', '070802011102'], [3, '26915', '070802050807'], [3, '26915', '071000040910'], [3, '26915', '071000070702'], [3, '26915', '071000080502'], [3, '26915', '071000080602'], [3, '26915', '071000090708'], [3, '26915', '071300100203'], [3, '26915', '102300010607'], [3, '26915', '102300030509'], [3, '26915', '102300031003'], [3, '26915', '102300031403'], [3, '26915', '102300050303'], [3, '26915', '102300070305'], [3, '26915', '102400010302']]
# run_info.append("3")
# run_info.append("26915")
# run_info.append("070801070304")
# run_info.append("9") #070801070304
# print(run_info)

if __name__ == "__main__":
    # try:
    #     class Logger(object):
    #         def __init__(self):
    #             self.terminal = sys.stdout
    #             self.log = open(fr"D:\DEP_nrcs_gully_test6\run_logs\gap_dist_preproc_log_{run_info[1]}mres_{run_info[2]}_{run_info[3]}_{run_info[4]}msnap.txt", "a")
        
    #         def write(self, message):
    #             self.terminal.write(message)
    #             self.log.write(message)  

    #         def flush(self):
    #             # this flush method is needed for python 3 compatibility.
    #             # this handles the flush command by doing nothing.
    #             # you might want to specify some extra behavior here.
    #             pass    

    #     sys.stdout = Logger()
    
    # GapDistancePreprocessing(run_info[1:])
    
    try:
        GapDistancePreprocessing(run_info[1:])
    except Exception as e:
        print(f"error on {run_info[1:]}, moving on")
        print(run_info)
        resolution=run_info[1]
        wkid=run_info[2]
        huc12=run_info[3]
        snap=run_info[4]
        tb_str=''.join(tb.format_exception(None, e, e.__traceback__))
        print(type(tb_str))
        error_list=run_info
        error_list.append(tb_str)
        print(error_list)
        pickle_path=opj(f"E:\\DEP_nrcs_gully_test6\\gap_dist_processing",opj(huc12[:8],f"error_parms_list_r{resolution}w{wkid}h{huc12}s{snap}"))
        write_list_pickle(error_list,pickle_path)
        pass
    
#     # GapDistancePreprocessing([3, '26915', '102400010302', 9])
#     # except:
#     #     print(f"error on {run_info[1:]}, skipping")
#     #     arcpy.management.Delete("memory")
        
# # %%
