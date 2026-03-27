#%%
import arcpy
from arcpy.sa import *
import numpy

#checkout extensions and set environment variables
arcpy.CheckOutExtension("spatial")
arcpy.env.overwriteOutput = True


#%%
def grid_order_downstream_flow_cell(grid_order_raster_path, flow_direction_raster_path):
    
    
    go_raster=arcpy.Raster(grid_order_raster_path)
    fd_raster=arcpy.Raster(flow_direction_raster_path)

    cell_width=go_raster.meanCellWidth
    cell_height=go_raster.meanCellHeight
    

    xmin=fd_raster.extent.XMin
    xmax=fd_raster.extent.XMax
    ymin=fd_raster.extent.YMin
    ymax=fd_raster.extent.YMax

    #%%
    

    cliping_extent=fr"{xmin+cell_width} {ymin+cell_height} {xmax-cell_width} {ymax-cell_height}"

    print(cliping_extent)
    # %%
    trimmed_fd_path="fd_trimmed"
    arcpy.Clip_management(fd_raster, cliping_extent, trimmed_fd_path)
    trimmed_fd=arcpy.Raster(trimmed_fd_path)
    #1 R
    arcpy.management.Shift(go_raster, "r_shift", cell_width*-1, 0, fd_raster)
    #2 BR
    arcpy.management.Shift(go_raster, "br_shift", cell_width*-1, cell_height, fd_raster)
    #4 B
    arcpy.management.Shift(go_raster, "b_shift", 0, cell_height, fd_raster)
    #8 BL
    arcpy.management.Shift(go_raster, "bl_shift", cell_width, cell_height, fd_raster)
    #16 L
    arcpy.management.Shift(go_raster, "l_shift", cell_width, 0, fd_raster)
    #32 UL
    arcpy.management.Shift(go_raster, "ul_shift", cell_width, cell_height*-1, fd_raster)
    #64 U
    arcpy.management.Shift(go_raster, "u_shift", 0, cell_height*-1, fd_raster)
    #128 UR
    arcpy.management.Shift(go_raster, "ur_shift", cell_width*-1, cell_height*-1, fd_raster)

    # go_array=arcpy.RasterToNumPyArray(go_path)

    # outCon = Con(inRaster, inTrueRaster, inFalseConstant, whereClause)
    
    fd_go=Con(trimmed_fd,"r_shift",Con(trimmed_fd,"br_shift",Con(trimmed_fd,"b_shift",Con(trimmed_fd,"bl_shift",Con(trimmed_fd,"l_shift",Con(trimmed_fd,"ul_shift",Con(trimmed_fd,"u_shift",Con(trimmed_fd,"ur_shift",'',"VALUE = 128"),"VALUE = 64"),"VALUE = 32"),"VALUE = 16"),"VALUE = 8"),"VALUE = 4"),"VALUE = 2"),"VALUE = 1")

    
    return(fd_go)



#%%
def grid_order_upstream_flow_cells_maximum(grid_order_raster_path, flow_direction_raster_path):
    
    
    go_raster=arcpy.Raster(grid_order_raster_path)
    fd_raster=arcpy.Raster(flow_direction_raster_path)

    cell_width=go_raster.meanCellWidth
    cell_height=go_raster.meanCellHeight
    

    xmin=fd_raster.extent.XMin
    xmax=fd_raster.extent.XMax
    ymin=fd_raster.extent.YMin
    ymax=fd_raster.extent.YMax

    #%%
    

    cliping_extent=fr"{xmin+cell_width} {ymin+cell_height} {xmax-cell_width} {ymax-cell_height}"

    # print(cliping_extent)
    # %%
    trimmed_fd_path=r"memory\fd_trimmed"
    arcpy.Clip_management(fd_raster, cliping_extent, trimmed_fd_path)
    
    trimmed_fd=arcpy.Raster(trimmed_fd_path)
    
    r_trim=Con(trimmed_fd,go_raster,0, "VALUE = 1")
    br_trim=Con(trimmed_fd,go_raster,0, "VALUE = 2")
    b_trim=Con(trimmed_fd,go_raster,0, "VALUE = 4")
    bl_trim=Con(trimmed_fd,go_raster,0, "VALUE = 8")
    l_trim=Con(trimmed_fd,go_raster,0, "VALUE = 16")
    ul_trim=Con(trimmed_fd,go_raster,0, "VALUE = 32")
    u_trim=Con(trimmed_fd,go_raster,0, "VALUE = 64")
    ur_trim=Con(trimmed_fd,go_raster,0, "VALUE = 128")

    #1 R
    arcpy.management.Shift(r_trim, r"memory\r_shift", cell_width, 0, fd_raster)
    #2 BR
    arcpy.management.Shift(br_trim, r"memory\br_shift", cell_width, cell_height*-1, fd_raster)
    #4 B
    arcpy.management.Shift(b_trim, r"memory\b_shift", 0, cell_height*-1, fd_raster)
    #8 BL
    arcpy.management.Shift(bl_trim, r"memory\bl_shift", cell_width*-1, cell_height*-1, fd_raster)
    #16 L
    arcpy.management.Shift(l_trim, r"memory\l_shift", cell_width*-1, 0, fd_raster)
    #32 UL
    arcpy.management.Shift(ul_trim, r"memory\ul_shift", cell_width*-1, cell_height, fd_raster)
    #64 U
    arcpy.management.Shift(u_trim, r"memory\u_shift", 0, cell_height, fd_raster)
    #128 UR
    arcpy.management.Shift(ur_trim, r"memory\ur_shift", cell_width, cell_height, fd_raster)

    # go_array=arcpy.RasterToNumPyArray(go_path)
    
    # outCon = Con(inRaster, inTrueRaster, inFalseConstant, whereClause)
    # r_ras=arcpy.Raster("r_shift")
    # br_ras=
    # b_ras=
    # bl_ras=
    # l_ras=
    # ul_ras=
    # u_ras=
    # ur_ras=

    


    # up_fd_go=Con(trimmed_fd,"r_shift",Con(trimmed_fd,"br_shift",Con(trimmed_fd,"b_shift",Con(trimmed_fd,"bl_shift",Con(trimmed_fd,"l_shift",Con(trimmed_fd,"ul_shift",Con(trimmed_fd,"u_shift",Con(trimmed_fd,"ur_shift",'',"VALUE = 128"),"VALUE = 64"),"VALUE = 32"),"VALUE = 16"),"VALUE = 8"),"VALUE = 4"),"VALUE = 2"),"VALUE = 1")
    up_fd_go = CellStatistics([r"memory\r_shift",r"memory\br_shift",r"memory\b_shift",r"memory\bl_shift",
                               r"memory\l_shift",r"memory\ul_shift",r"memory\u_shift",r"memory\ur_shift"], "MAXIMUM")

    
    
    return(up_fd_go)
#%%
# arcpy.env.workspace=r"C:\tim_stuff\testing_grounds\grid_order_change"
# arcpy.env.overwriteOutput=True

# go_path=r"C:\Users\tsklenar\Documents\ArcGIS\Projects\MyProject1\MyProject1.gdb\grid_order_with_sinks_dropped"
# fd_path=r"C:\Users\tsklenar\Documents\ArcGIS\Projects\MyProject1\MyProject1.gdb\Con_FlowDir_102400060304"

# go_raster=arcpy.Raster(go_path)
# fd_raster=arcpy.Raster(fd_path)



# xmin=fd_raster.extent.XMin
# xmax=fd_raster.extent.XMax
# ymin=fd_raster.extent.YMin
# ymax=fd_raster.extent.YMax

# #%%
# trimmed_fd="fd_trimmed"

# cliping_extent=fr"{xmin+cell_width} {ymin+cell_height} {xmax-cell_width} {ymax-cell_height}"

# print(cliping_extent)
# # %%
# arcpy.Clip_management(fd_raster, cliping_extent, trimmed_fd)

# print(ymax)

# downstream_grid_order=grid_order_downstream_flow_direction(go_path,fd_path)
# #%%
# downstream_grid_order.save(r"D:\raster practice\090300010707_fd_go.tif")

# highest_upstream_grid_order=grid_order_upstream_flow_cells_maximum(go_path,fd_path)

# highest_upstream_grid_order.save(r"C:\tim_stuff\testing_grounds\grid_order_change\102400060304_up_fd_go.tif")

# print(numpy.info(go_array))
# print(go_array.shape)
# print(go_array.ndim)
# arcpy.management.Delete("memory\\")