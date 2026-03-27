#%%
import arcpy
import sys
import arcpy.management
import numpy
import arcpy.analysis
import arcpy.conversion
sys.path.append(r"C:\git_repos\tsklenar\dep_utilities")
import tim_utils
from tim_utils import read_a_pickle,write_dict_pickle,write_list_pickle
from arcgis.features import GeoAccessor
import pandas as pd
import os
from os.path import join as opj
import time
import traceback as tb
# tim_utils.check_m_drive()

arcpy.CheckOutExtension("spatial")
import arcpy.sa

# if not os.path.isdir('M:\\DEP'):

#     cmd = "net use M: \\\\el3321-03.ae.iastate.edu\\M$"

#     os.system(cmd)


arcpy.env.overwriteOutput = True
#%%
expected_num_args=6

run_info=sys.argv

for each in sys.argv:
    if "jupyter" in each:
        run_info=[sys.argv[0]]

if len(run_info) == 1:
    res,wkid,huc,snap_dist,uniq_id_list_path=[1, '26915', '071000080602', 3, 'E:\\DEP_nrcs_gully_test6\\gap_dist_processing\\07100008\\unique_ids_list_r1_p26915_h071000080602_s3.pkl']
    info_list=[res,wkid,huc,snap_dist,uniq_id_list_path]
    for each_parm in info_list:
        run_info.append(each_parm)
    # res,wkid,huc,snap_dist,uniq_id=[1,'26915','102300031403',3,10565]
    #[3, '26915', '102400010302', 9, 10881]#[2, '26915', "102300031403", 9,10157]# print("running from terminal")
    # pass

elif len(run_info) == expected_num_args:
    # print("Running from another python script")
    res,wkid,huc,snap_dist,uniq_id_list_path=run_info[1:]
    

else:   
    print("Wrong number of sys.arv values")


def GapDistanceCalculator(resolution,huc12,projection_WKID,snap_distance,unique_flowpath_id):
    
    
   

    locDict,locDictVer=tim_utils.PathsDictionaryMaker(resolution=resolution,huc12=huc12,projection_WKID=projection_WKID,snap_distance=snap_distance)
    huc8=huc12[:8]

    #variables for previously processed data
    snap_processing_directory_path=opj(locDictVer["gully_processing"],"gap_dist_processing",huc8)
    snap_gdb_name=f"{huc12}_{resolution}m_res_{snap_distance}m_snap.gdb"
    snap_processing_gdb=opj(snap_processing_directory_path,snap_gdb_name)
    snap_points_feature_name=f"snapped_gullies_feature_{huc12}_{resolution}m_res_{snap_distance}m_snap"
    snap_points_path=opj(snap_processing_gdb,snap_points_feature_name)
    valid_flow_areas_tif=opj(snap_processing_directory_path,f"valid_prediction_area_raster_{resolution}m_{projection_WKID}_{huc12}_{snap_distance}m.tif")
    flow_dir=locDictVer["ag_fd"]
    ti_sca=locDictVer["specific_contributing_area_raster"]
    ti_spi=locDictVer["stream_power_raster"]
    ti_mod_spi=locDictVer["modified_stream_power_raster"]
    ti_cti=locDictVer["compound_topo_index_raster"]
    ti_gord=locDictVer["grid_order_change"]
    tis_loc_list=[flow_dir,ti_sca,ti_spi,ti_mod_spi,ti_cti,ti_gord]
    
    valid_flow_data_suffix=f"h{huc12}_r{resolution}_s{snap_distance}"
    valid_flow_tif_string_to_replace=f"{resolution}m_{huc12}"
    
    valid_flow_dir,valid_sca,valid_spi,valid_mod_spi,valid_cti,valid_gord=[opj(os.path.dirname(ti_path),huc12,os.path.basename(ti_path)).replace(valid_flow_tif_string_to_replace,valid_flow_data_suffix) for ti_path in tis_loc_list]

    tis_res_list=[valid_flow_dir,valid_sca,valid_spi,valid_mod_spi,valid_cti,valid_gord]

    # print(tis_loc_list)

    #variables for new data
    mem_name=locDictVer["memory_name_prefix"]
    unique_dataset_name=f"{mem_name}_id{unique_flowpath_id}"
    processing_directory_path=opj(locDictVer["gully_processing"],"gap_distance_results",huc8,huc12)
    gdb_name=f"gap_dist_proc_{unique_dataset_name}.gdb"
    processing_gdb=opj(snap_processing_directory_path,snap_gdb_name)
    
    if not os.path.exists(processing_directory_path):
        os.makedirs(processing_directory_path)
        arcpy.management.CreateFileGDB(processing_directory_path, gdb_name)

    elif not os.path.exists(processing_gdb):
        arcpy.management.CreateFileGDB(processing_directory_path, gdb_name)

    results_df_path=opj(processing_directory_path,f"gap_dist_{unique_dataset_name}.pkl")
    

    arcpy.env.workspace=processing_gdb
    arcpy.env.scratchWorkspace="memory\\"
    arcpy.env.snapRaster=valid_flow_areas_tif
    arcpy.env.cellSize=valid_flow_areas_tif
    
    
    partial_gully_flow_area=arcpy.sa.SetNull(valid_flow_areas_tif,valid_flow_areas_tif,f"VALUE <> {int(unique_flowpath_id)}")
    # print(arcpy.Raster(partial_gully_flow_area).minimum)
    # print(arcpy.Raster(partial_gully_flow_area).maximum)
    # partial_gully_flow_area.save(rf"E:\DEP_nrcs_gully_test6\gap_distance_results\07080201\070802011102\{res}_{snap_distance}.tif")

    # partial_gully_flow_area.save(opj(processing_directory_path,f"partial_flow_{unique_dataset_name}.tif"))
    # print(arcpy.Raster(partial_gully_flow_area).pixelType)
    if not arcpy.Raster.isEmpty(partial_gully_flow_area):
        # print(arcpy.Raster(partial_gully_flow_area))
        with arcpy.EnvManager(workspace=snap_processing_gdb):
            if arcpy.Exists(snap_points_feature_name):
                while not arcpy.TestSchemaLock(snap_points_feature_name):
                    print(f"schemalock not availible on parms {resolution}, {huc12}, {projection_WKID}, {snap_distance}, {unique_flowpath_id}, sleeping for a bit")
                    time.sleep(30)
            else:
                raise Exception(f"gully name {snap_points_feature_name} wrong on huc {huc12}, gdb name {snap_processing_gdb}")
        
            snapped_eg_heads_ftr=opj("memory",f"{unique_dataset_name}{snap_points_feature_name}")
            arcpy.management.CopyFeatures(snap_points_feature_name,snapped_eg_heads_ftr)
        
        

        selection_where_clause=f'"unique_flowpath_number" = {int(unique_flowpath_id)}'
        current_eg_head_ftr=opj("memory",f"selected_eg{unique_dataset_name}")
        arcpy.analysis.Select(snapped_eg_heads_ftr,current_eg_head_ftr,selection_where_clause)
        
        arcpy.CopyFeatures_management(current_eg_head_ftr,"selected_eg_head_ftr_30968")

        flow_accumulation=locDictVer["ag_fa"]

        downstream_flowpath=arcpy.sa.OptimalPathAsRaster(in_destination_data=current_eg_head_ftr,
                                                        in_distance_accumulation_raster=flow_accumulation,
                                                        in_back_direction_raster=valid_flow_dir)
        
        downstream_flowpath_with_id=arcpy.sa.Con(downstream_flowpath,int(unique_flowpath_id))#,'',"VALUE > 0")
                                # pixel_type_str="32_BIT_UNSIGNED"
        # print(arcpy.Raster(downstream_flowpath).pixelType)
        # print(arcpy.Raster(downstream_flowpath).minimum)
        # print(arcpy.Raster(downstream_flowpath).maximum)
        # print(arcpy.Raster(downstream_flowpath_with_id).pixelType)
        # print(arcpy.Raster(downstream_flowpath_with_id).minimum)
        # print(arcpy.Raster(downstream_flowpath_with_id).maximum)
        gully_flow_name=f"gully_flow_mosiac_{unique_dataset_name}"

        # test_dir=r"E:\DEP_nrcs_gully_test6\gap_distance_results\07080201\070802011102"
        # test_name=f"{res}_{snap_distance}_{unique_flowpath_id}.tif"

        arcpy.MosaicToNewRaster_management(input_rasters=[downstream_flowpath_with_id,partial_gully_flow_area],
                                        output_location="memory\\",raster_dataset_name_with_extension=gully_flow_name,
                                        pixel_type="32_BIT_SIGNED", number_of_bands=1, mosaic_method="MAXIMUM")

        

        full_gully_flow_area=opj("memory",gully_flow_name)
        
        arcpy.CopyRaster_management(opj("memory",gully_flow_name),"full_gully_area_30968")

        clipping_ftr_name=opj("memory",f"clip_ftr_{unique_dataset_name}")
        clipping_extent_ftr=arcpy.conversion.RasterToPolygon(full_gully_flow_area,clipping_ftr_name,"NO_SIMPLIFY", "VALUE", "MULTIPLE_OUTER_PART")
        
        arcpy.CopyFeatures_management(clipping_extent_ftr,"clipping_geometery_30968")

        full_gord=locDictVer["GordRaster"]

        full_gully_flow_dir=opj("memory",f"full_gully_flow_dir_{unique_dataset_name}")
        full_gully_sca=opj("memory",f"full_gully_sca_{unique_dataset_name}")
        full_gully_spi=opj("memory",f"full_gully_spi_{unique_dataset_name}")
        full_gully_mod_spi=opj("memory",f"full_gully_mod_spi_{unique_dataset_name}")
        full_gully_cti=opj("memory",f"full_gully_cti_{unique_dataset_name}")
        full_gully_gord=opj("memory",f"full_gully_gord_{unique_dataset_name}")
        full_gully_gord_first_cells=opj("memory",f"full_gully_gord_first_cells_{unique_dataset_name}")
        
        print(valid_flow_dir)

        arcpy.Clip_management(in_raster=valid_flow_dir,in_template_dataset=clipping_extent_ftr,out_raster=full_gully_flow_dir,clipping_geometry="ClippingGeometry")
        arcpy.Clip_management(in_raster=valid_sca,in_template_dataset=clipping_extent_ftr,out_raster=full_gully_sca,clipping_geometry="ClippingGeometry")
        arcpy.Clip_management(in_raster=valid_spi,in_template_dataset=clipping_extent_ftr,out_raster=full_gully_spi,clipping_geometry="ClippingGeometry")
        arcpy.Clip_management(in_raster=valid_mod_spi,in_template_dataset=clipping_extent_ftr,out_raster=full_gully_mod_spi,clipping_geometry="ClippingGeometry")
        arcpy.Clip_management(in_raster=valid_cti,in_template_dataset=clipping_extent_ftr,out_raster=full_gully_cti,clipping_geometry="ClippingGeometry")
        arcpy.Clip_management(in_raster=full_gord,in_template_dataset=clipping_extent_ftr,out_raster=full_gully_gord,clipping_geometry="ClippingGeometry")
        arcpy.Clip_management(in_raster=valid_gord,in_template_dataset=clipping_extent_ftr,out_raster=full_gully_gord_first_cells,clipping_geometry="ClippingGeometry")
        
        fixed_full_gully_sca=opj("memory",f"fixed_full_gully_sca_{unique_dataset_name}")
        fixed_full_gully_spi=opj("memory",f"fixed_full_gully_spi_{unique_dataset_name}")
        fixed_full_gully_mod_spi=opj("memory",f"fixed_full_gully_mod_spi_{unique_dataset_name}")
        fixed_full_gully_cti=opj("memory",f"fixed_full_gully_cti_{unique_dataset_name}")
        fixed_full_gully_gord=opj("memory",f"fixed_full_gully_gord_{unique_dataset_name}")
        fixed_full_gully_gord_first_cells=opj("memory",f"fixed_full_gully_gord_first_cells_{unique_dataset_name}")
        
        arcpy.management.CopyRaster(in_raster=full_gully_sca,out_rasterdataset=fixed_full_gully_sca,pixel_type="32_BIT_FLOAT",nodata_value="-3.402823466e+38")
        arcpy.management.CopyRaster(in_raster=full_gully_spi,out_rasterdataset=fixed_full_gully_spi,pixel_type="32_BIT_FLOAT",nodata_value="-3.402823466e+38")
        arcpy.management.CopyRaster(in_raster=full_gully_mod_spi,out_rasterdataset=fixed_full_gully_mod_spi,pixel_type="32_BIT_FLOAT",nodata_value="-3.402823466e+38")
        arcpy.management.CopyRaster(in_raster=full_gully_cti,out_rasterdataset=fixed_full_gully_cti,pixel_type="32_BIT_FLOAT",nodata_value="-3.402823466e+38")
        arcpy.management.CopyRaster(in_raster=full_gully_gord,out_rasterdataset=fixed_full_gully_gord,pixel_type="32_BIT_FLOAT",nodata_value="-3.402823466e+38")
        arcpy.management.CopyRaster(in_raster=full_gully_gord_first_cells,out_rasterdataset=fixed_full_gully_gord_first_cells,pixel_type="32_BIT_FLOAT",nodata_value="-3.402823466e+38")

        arcpy.CopyRaster_management(full_gully_flow_dir,"gully_flow_direction_30968")

        full_gully_downstream=arcpy.sa.FlowLength(full_gully_flow_dir,"DOWNSTREAM")
        current_gully_downstream_distance_ftr=opj("memory",f"gully_downstream_len_{unique_dataset_name}")
        full_gully_downstream.save("downstream_gully_dist_30968")
        arcpy.sa.ExtractValuesToPoints(current_eg_head_ftr,full_gully_downstream,current_gully_downstream_distance_ftr)
        # fields=arcpy.ListFields(current_gully_downstream_distance_ftr)
        # for field in fields:
        #      print(f"{field.name} is {field.type} type")
        arcpy.CopyFeatures_management(opj("memory",current_gully_downstream_distance_ftr),"gully_dwn_dst_ftr_30968")
        # arcpy.sa.ExtractValuesToPoints(current_eg_head_ftr,full_gully_downstream,"downstream_dist")
        
        # counter=0
        with arcpy.da.SearchCursor(current_gully_downstream_distance_ftr,"RASTERVALU") as downstream_list:
            print(downstream_list)
            # for each in downstream_list:
            #     print
            for downstream_dist in downstream_list:
                print(downstream_dist)
                # print(downstream_dist[0])
                gully_len=float(downstream_dist[0])
                # counter+=1
                # print(counter)

        relative_dist_ras=arcpy.Raster(full_gully_downstream)-gully_len

        fixed_relative_dist_ras=opj("memory",f"fixed_relative_dist_ras_{unique_dataset_name}")
        arcpy.management.CopyRaster(in_raster=relative_dist_ras,out_rasterdataset=fixed_relative_dist_ras,pixel_type="32_BIT_FLOAT",nodata_value="-3.402823466e+38")

        bands_list=[fixed_relative_dist_ras,fixed_full_gully_sca,fixed_full_gully_spi,fixed_full_gully_mod_spi,fixed_full_gully_cti,fixed_full_gully_gord,fixed_full_gully_gord_first_cells]

        for each_band in bands_list:
            each_band=arcpy.sa.SetNull(each_band,each_band)

        composited_raster=opj("memory",f"composite_ras_{unique_dataset_name}")

        arcpy.CompositeBands_management(list(bands_list), composited_raster)

        composite_save_path=opj(processing_directory_path,f"composite_raster_{unique_dataset_name}.tif")
        arcpy.Raster(composited_raster).save(composite_save_path)

        composite_array=arcpy.RasterToNumPyArray(arcpy.Raster(composited_raster))

        composite_array_save_path=opj(processing_directory_path,f"composite_array_{unique_dataset_name}")

        numpy.save(composite_array_save_path,composite_array)
    
    else:
        raise Exception(f"partial gully flow area for {unique_dataset_name} is empty or doesn't exist")


    # with arcpy.EnvManager(workspace="memory"):

    #     r_del=arcpy.ListRasters(f"*{unique_dataset_name}*")
    # # print(r_del)
    #     ras_del_list=[f"memory\\{ras_name}" for ras_name in r_del]
    # # print(f"ras_del_list: {ras_del_list}")

    #     f_del=arcpy.ListFeatureClasses(f"*{unique_dataset_name}*")
    # # print(f_del)
    #     ftr_del_list=[f"memory\\{ftr_name}" for ftr_name in f_del]
    
    # if len(ras_del_list) != 0:
    #     arcpy.management.Delete(list(ras_del_list))  
    # if len(ftr_del_list) != 0:
    #     arcpy.management.Delete(list(ftr_del_list))         
          

if __name__ == "__main__":
    try:
        # temp_list=read_a_pickle(uniq_id_list_path)
        # unique_id_list=[]
        # for each_id in temp_list:
        #     if int(each_id) > 65535:
        #         unique_id_list.append(each_id)

        # print(f"ids for {huc} {res} {snap_dist}: {unique_id_list}")
        uniq_id=30968
        GapDistanceCalculator(res,huc,wkid,snap_dist,uniq_id)
        # unique_id_list=read_a_pickle(uniq_id_list_path)
        # for uniq_id in unique_id_list:
        #     # print(f"running {uniq_id} in huc {huc}")
        #     GapDistanceCalculator(res,huc,wkid,snap_dist,uniq_id)
    
    except Exception as e:
        
        print(f"error on {run_info[1:]}, moving on")
        tb_str=''.join(tb.format_exception(None, e, e.__traceback__))
        print(type(tb_str))
        error_list=run_info
        error_list.append(uniq_id)
        error_list.append(tb_str)
        print(error_list)
        # print(e_info,"\r",e_info.__traceback__)
        pickle_path=opj(f"E:\\DEP_nrcs_gully_test6\\gap_distance_results","errors",huc[:8],huc,f"gap_distance_error_r{res}w{wkid}h{huc}s{snap_dist}id{uniq_id}.pkl")
        if not os.path.exists(os.path.dirname(pickle_path)):
            os.makedirs(os.path.dirname(pickle_path))
        write_list_pickle(error_list,pickle_path)