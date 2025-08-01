# -*- coding: utf-8 -*-
import os
import matplotlib.pyplot as plt
import numpy as np
from operator import add
from numpy.lib.function_base import angle
import rasterio
import matplotlib.pyplot as plt
from pysheds.grid import Grid
from aquipy.visualization import plot_fll_single
import rasterio as rio


DIRMAP = (1, 2, 3, 4, 5, 6, 7, 8)
# indices for x,y indexing
# DELTA_INDICES = [(0, 1), (1, 1), (1, 0), (1, -1), (0, -1), (-1, -1), (-1, 0), (-1, 1)]
# indices for y,x indexing
DELTA_INDICES = [(-1, 0), (-1, 1), (0, 1), (1, 1), (1, 0), (1, -1), (0, -1), (-1, -1)]
NODATA = [32767, -1]


def get_boundary_of_data_in_raster(dem_tiff, no_data_value):
    # make grid instance
    grid = Grid()
    # read raster
    print(dem_tiff)
    grid.read_raster(dem_tiff, data_name="dem", no_data_value=no_data_value)
    print(grid)
    
    dem_raster = grid.view("dem")
    # get mask
    mask = dem_raster != no_data_value
    # solve problems with dtype
    # AttributeError: 'memoryview' object has no attribute 'dtype'
    mask = np.array(mask, dtype=np.uint8)
    # get the coordinates of the border of the catchment
    shape = rio.features.shapes(mask)
    # save all points from all polygones in list
    points = []
    for polygone, value in shape:
        a = []
        b = []
        for point in polygone["coordinates"][0]:
            a.append(point[0])
            b.append(point[1])
            points.append((int(point[1]), int(point[0])))
        # plt.plot(a,b)
    # plt.show()
    return points


def smooth_flowdir(flowdir, level, dirmap=DIRMAP, delta_indices=DELTA_INDICES):
    """
    Smooth the flow direction.

    Every cell gets a new value according to the arithmetic mean of the
    surrounding values. The flow direction is first mapped to the resulting
    vector=relative index from the pointer cell following the flow direction.
    The arithmetic mean of the vectors is determined for a certain level. The
    resulting value is mapped back to a resulting number in the dirmap and this
    value is assigned to the pointer cell.
    """

    flowdir_smoothed = np.zeros_like(flowdir)
    indices = index_generator(level)

    for i in range(np.shape(flowdir)[0]):
        print(
            " Calculating smoothed flow direction:",
            int(np.around(i / np.shape(flowdir)[0] * 100, 0)),
            "%",
            end="\r",
        )
        for j in range(np.shape(flowdir)[1]):
            vectors = []
            for delta_index in indices:
                new_index = tuple(map(add, (i, j), delta_index))
                try:
                    cc_dir = flowdir[new_index]
                except IndexError:
                    vectors.append((np.nan, np.nan))
                    break
                if cc_dir == -1:
                    vectors.append((np.nan, np.nan))
                    continue
                if cc_dir == 0:
                    vectors.append((np.nan, np.nan))
                    continue
                if cc_dir in NODATA or np.isnan(cc_dir):
                    vectors.append((np.nan, np.nan))
                    continue
                vectors.append(delta_indices[dirmap.index(cc_dir)])
            if vectors == []:
                flowdir_smoothed[i, j] = np.nan
                continue
            v_avg = np.nanmean(vectors, axis=0)
            if v_avg[0] == 0 and v_avg[1] == 0:
                flowdir_smoothed[i, j] = 0
                continue
            if any([i for i in np.isnan(v_avg)]):
                flowdir_smoothed[i, j] = np.nan
                continue
            angle = get_angle(v_avg)
            flowdir_smoothed[i, j] = get_flowdir(angle=angle, dirmap=dirmap)
    print("\nDone.")
    return flowdir_smoothed


def unit_vector(vector):
    """Returns the unit vector of the vector."""
    v_unit = vector / np.linalg.norm(vector)
    return v_unit


def get_angle(v1):
    """Returns the angle in radians between vectors 'v1' and 'v2'::"""
    v2 = (0, -1)
    v1_u = unit_vector(v1)
    v2_u = unit_vector(v2)

    a = np.rad2deg(np.arccos(np.clip(np.dot(v1_u, v2_u), -1.0, 1.0)))
    if v1[0] > 0:
        a = -1 * (a - 360)
    return a


def get_flowdir(angle, dirmap):
    """
    returns the value of the flowdir for a given angle.
    """
    angle = angle - (angle // 360) * 360

    if angle < 0:
        angle = angle + 360

    upper = [22.5, 67.5, 112.5, 157.5, 202.5, 247.5, 292.5, 337.5, 360]
    lower = [0, 22.5, 67.5, 112.5, 157.5, 202.5, 247.5, 292.5, 337.5]
    octant = [7, 8, 1, 2, 3, 4, 5, 6, 7]

    for i, (o, u, l) in enumerate(zip(octant, upper, lower)):
        if l <= angle <= u:
            return o


def is_river(index, river):
    if river[index] > 0:
        print("! - Reached river")
        return True, "river"
    else:
        return False, "hill"


def is_valley(index, field):
    center = field[index]
    y = index[0]
    x = index[1]

    gradients = []

    for dy, dx in DELTA_INDICES:
        value = field[y + dy, x + dx]
        gradient = value - center
        gradients.append(gradient)
    if all([i > 0 for i in gradients]):
        print("! - Reached valley")
        return True, "valley"
    else:
        return False, "hill"


def is_plateau(index, field):
    center = field[index]
    y = index[0]
    x = index[1]

    gradients = []

    for dy, dx in DELTA_INDICES:
        value = field[y + dy, x + dx]
        gradient = value - center
        gradients.append(gradient)
    if all([i < 0 for i in gradients]):
        print("! - Reached plateau")
        return True, "plateau"
    else:
        return False, "hill"


def is_domain_boundary(index):
    if index[0] == 0 or index[1] == 0:
        print("! - Reached raster boundary")
        return True, "boundary"
    else:
        return False, "hill"


def is_data_boundary(index, data_boundary):
    if data_boundary == None:
        return False, "no_data_boundary_provided"
    else:
        index = tuple(index)
        if index in data_boundary:
            print("! - Reached data boundary")
            return True, "data_boundary"
        else:
            return False, "no_data_boundary"


def is_hydrogeol_border(index, hydrogeol):
    if hydrogeol[index] == 1:
        print("! - Reached hydrogeol. border")
        return True, "geolborder"
    else:
        return False, "hill"


def fll(index, field, river, flowdir, direction="down", data_boundary=None):

    is_what = "hill"
    path = []
    new_index = index
    print("! - Starting tracing for location", index, "with direction", direction)

    try:
        if field[index] in NODATA:
            print("At index", index, "the input field has no data.")
            return np.nan
    except IndexError:
        print(f"Index {index} is out of bounds for axis 1 with size 5095")
        return np.nan
    
    # continue until pointer (current index of the cell) is not on a hill any more
    while is_what == "hill":
        # add the pointer to the path
        path.append(new_index)

        if direction == "up":
            # anytrue = [is_valley(new_index, field)[0], is_plateau(new_index, field)[0], is_domain_boundary(new_index)[0]]
            anytrue = [
                is_plateau(new_index, field)[0],
                is_domain_boundary(new_index)[0],
                is_data_boundary(new_index, data_boundary)[0],
            ]
        elif direction == "down":
            anytrue = [
                is_river(new_index, river)[0],
                is_domain_boundary(new_index)[0],
                is_data_boundary(new_index, data_boundary)[0],
            ]
        # stop if any of the contidions above evaluates to true
        if any(anytrue) == True:
            is_what = "no hill"
        else:
            # get the value of the flow direction of the pointer cell
            cc_dir = flowdir[new_index]
            # check if the flow dir has -1, if yes, take same increment as before
            if cc_dir == -1:
                print(
                    "! - The flow direction has erroneous/no data in this cell. Taking same increment as before..."
                )
                cc_dir = flowdir[path[-1]]
                break
            # check if the flow dir has -1, if yes, take same increment as before
            if np.isnan(cc_dir):
                print(
                    "! - The flow direction has no data in this cell. Taking same increment as before..."
                )
                cc_dir = flowdir[path[-1]]
                break
            if cc_dir == 0:
                print(
                    "! - The flow direction has 0 in this cell. Taking same increment as before..."
                )
                cc_dir = flowdir[path[-1]]
                break
            if cc_dir in NODATA:
                print("! - Reached no-data cell. Stopping.")
                is_what = "no-data"
                break
            # get the relative index from the pointer cell on towards the next cell following the flowdir
            delta_index = get_index(cc_dir, direction)
            new_index = tuple(map(add, new_index, delta_index))
            if new_index in path:
                print("! - Oscillation! Stopping. Assuming Pleateau.")
                new_index = tuple(map(add, path[-1], delta_index))
                break
    print("## ---------------------------- ##")
    return path


def get_index(value, direction, dirmap=DIRMAP):
    """
    Get the relative index of the cell based on the direction map.
    """
    print("! - Cell value of flow direction:", value)

    # find index
    if direction == "down":
        # index = list(filter(lambda x: dirmap[x] == value, range(len(dirmap))))[0]
        index = list(dirmap).index(value)
        return DELTA_INDICES[index]
    if direction == "up":
        dirmap = np.roll(dirmap, int(len(dirmap) / 2))
        # index = list(filter(lambda x: dirmap[x] == value, range(len(dirmap))))[0]
        index = list(dirmap).index(value)
        return DELTA_INDICES[index]


def preprocess_dem(dem_tiff, output_path, get_river=False, no_data_value=None):

    grid = Grid()
    grid.read_raster(dem_tiff, data_name="dem")

    if no_data_value is not None:
        grid.set_nodata = no_data_value

    # calculate the flooded DEM
    savepath = os.path.join(output_path, "flooded_dem.tif")
    if not os.path.exists(savepath):
        print("! - Calculating filled dem...")
        # Fill depressions in DEM
        grid.fill_depressions("dem", out_name="flooded_dem")
        grid.to_raster("flooded_dem", savepath)
    else:
        print(
            "! - The flooded file",
            savepath,
            "already exists. Taking this one for further processing.",
        )
        grid.read_raster(savepath, data_name="flooded_dem")
        grid.view("flooded_dem")

    # calculate the inflated DEM
    savepath = os.path.join(output_path, "inflated_dem.tif")
    if not os.path.exists(savepath):
        print("! - Calculating inflated dem...")
        # Resolve flats in DEM
        grid.resolve_flats("flooded_dem", out_name="inflated_dem")
        grid.to_raster("inflated_dem", savepath)
    else:
        print(
            "! - The inflated dem file",
            savepath,
            "already exists. Taking this one for further processing.",
        )
        grid.read_raster(savepath, data_name="inflated_dem")
    grid.view("inflated_dem")

    # calculate the flow direction
    savepath = os.path.join(output_path, "dir.tif")
    if not os.path.exists(savepath):
        print("! - Calculating flow direction...")
        # Specify directional mapping
        grid.flowdir(
            data="inflated_dem", out_name="dir", dirmap=DIRMAP, pits=0, flats=-1
        )
        grid.to_raster("dir", savepath)
    else:
        print(
            "! - The flow direction file",
            savepath,
            "already exists. Taking this one for further processing.",
        )
        grid.read_raster(savepath, data_name="dir")
    grid.view("dir")

    if get_river == True:
        # calculate the flow accumulation
        savepath = os.path.join(output_path, "acc.tif")
        if not os.path.exists(savepath):
            print("! - Calculating flow accumulation...")
            grid.accumulation(data="dir", dirmap=DIRMAP, out_name="acc")
            # cannot be saved due to a rasterio error: TypeError: invalid dtype: 'int64'
            grid.to_raster("acc", savepath, dtype=np.int32)
        else:
            print(
                "! - The flow accumulation file",
                savepath,
                "already exists. Taking this one for further processing.",
            )
            grid.read_raster(savepath, data_name="acc")
        return grid.view("dir"), grid.view("acc")
    else:
        return grid.view("dir")


def index_generator(level):
    """
    Generates the relative indices for all cells surrounding a center cell for
    different levels, i.e. distances of cells relative to the center cell.
    Center cell, i.e. (0,0) is included.
    """

    l = level

    u = [int(i) for i in np.linspace(-l, l, 2 * l + 1)]
    v = [i * -1 for i in u]

    indices = []

    for i in u:
        for j in v:
            indices.append((i, j))

    len(indices)
    return indices


def arc_length(path, cellsize):

    lengths = []
    for i in range(len(path) - 1):
        a = np.array(path[i])
        b = np.array(path[i + 1])
        lengths.append(np.linalg.norm(a - b))

    lengths = [i * cellsize for i in lengths]
    length = np.sum(lengths)
    return length


def dist(path, cellsize):
    a = np.array(path[0])
    b = np.array(path[-1])
    return np.linalg.norm(a - b) * cellsize


def calculate_fll(
    location,
    dem_tiff,
    fll_dir,
    smooth_fldir,
    savefig,
    layers,
    id,
    river_tiff=None,
    facc_thresh=100,
    comment="",
    no_data_value=None,
    zoom=20,
    return_path=False,
):

    # load rasters and take first band (assuming there is only 1)
    dem_allband = rasterio.open(dem_tiff)
    # print(dem_allband.crs)
    # print(dem_allband.bounds)
    dem = dem_allband.read(1)

    # get the boundary of the data
    if no_data_value is not None:
        if no_data_value > 0:
            print(
                """
            ! - WARNING: The no-data value of the DEM is posivite and might lead
                to errors while running the 'fill_depressions' method which
                finally leads to very flat areas without remaining topology.
                We recommend to set a large nagtive number (e.g. -9999) instead
                for the no-data value. Use 'aquipy.spaital.raster_replace_value'
                to perform the replacement easily.
                """
            )
        data_boundary = get_boundary_of_data_in_raster(dem_tiff, no_data_value)
    else:
        data_boundary = None

    if river_tiff is not None:
        river_allband = rasterio.open(river_tiff)
        river = river_allband.read(1)

        if dem_allband.bounds != river_allband.bounds:
            print("DEM and river raster have not been aligned.")
        if dem_allband.transform != river_allband.transform:
            print("DEM and river raster have different cellsize and/or bounds.")

    cellsize = dem_allband.transform[0]

    # calculate the flow direction and save intermediate products to disc
    if river_tiff is None:
        flowdir, flowacc = preprocess_dem(
            dem_tiff, fll_dir, get_river=True, no_data_value=no_data_value
        )
        # set threshold for flow accumulation
        river = np.where(flowacc > facc_thresh, 1, 0)
        comment = comment + "faccthresh" + str(facc_thresh)
    else:
        flowdir = preprocess_dem(
            dem_tiff, fll_dir, get_river=False, no_data_value=no_data_value
        )
        # set threshold for flow accumulation
        river = np.where(river > facc_thresh, 1, 0)

    # calculate the smoothed flow direction if requested
    if smooth_fldir != None:
        comment = comment + "_l" + str(smooth_fldir)
        savepath = os.path.join(
            fll_dir, "dir_smoothed_l" + str(smooth_fldir) + ".xaybzc"
        )
        if not os.path.exists(savepath):
            flowdir = smooth_flowdir(
                flowdir, level=smooth_fldir, dirmap=DIRMAP, delta_indices=DELTA_INDICES
            )
            np.savetxt(savepath, flowdir)
        else:
            print(
                "! - The smoothed flowdir file",
                savepath,
                "already exists. Taking this one for further processing.",
            )
        flowdir = np.loadtxt(savepath)

    # get the corresponding index based on spatial coordinates
    obspnt_idx = dem_allband.index(location[0], location[1])

    # calculate forward and backward path of particle with flow direction and location
    path_up = fll(
        index=obspnt_idx,
        field=dem,
        river=river,
        flowdir=flowdir,
        direction="up",
        data_boundary=data_boundary,
    )
    path_down = fll(
        index=obspnt_idx,
        field=dem,
        river=river,
        flowdir=flowdir,
        direction="down",
        data_boundary=data_boundary,
    )

    # check if path_down or path_up is none, then return nan
    if path_down == None or path_up == None:
            if return_path is True:
                return dist_up, dist_down, arc_length_up, arc_length_down, locs_up, locs_down
            else:
                return dist_up, dist_down, arc_length_up, arc_length_down


    # calculate the distances
    dist_up = int(dist(path_up, cellsize))
    dist_down = int(dist(path_down, cellsize))
    arc_length_up = int(arc_length(path_up, cellsize))
    arc_length_down = int(arc_length(path_down, cellsize))

    # make some plots
    plot_fll_single(
        path_up,
        path_down,
        obspnt_idx,
        id,
        dem,
        river,
        flowdir,
        gwlevel=None,
        comment=comment,
        layers=layers,
        output_path=fll_dir,
        savefig=savefig,
        zoom=zoom,
    )

    location_str = ",".join([str(i) for i in location])
    obspnt_idx_str = ",".join([str(i) for i in obspnt_idx])
    line = ",".join(
        [
            str(id),
            location_str,
            str(obspnt_idx_str),
            str(dist_up),
            str(dist_down),
            str(arc_length_up),
            str(arc_length_down),
            str(smooth_fldir),
            str(facc_thresh),
        ]
    )
    header = "id,x_coord,y_coord,x_idx,y_idx,dist_up,dist_down,arc_length_up,arc_length_down,smoothed,facc_thresh\n"
    # save results in a file
    savefile = os.path.join(fll_dir, "fll.csv")

    if os.path.exists(savefile):
        # Appending to file
        with open(savefile, "a") as file:
            file.write(line)
            file.write("\n")
    else:
        # Writing to file
        with open(savefile, "w") as file:
            file.write(header)
            file.write(line)
            file.write("\n")

    # convert intex to coordinates
    savefile_fllpath = os.path.join(fll_dir, "fll_path.csv")
    locs_up = [dem_allband.xy(i[0], i[1]) for i in path_up]
    locs_down = [dem_allband.xy(i[0], i[1]) for i in path_down]

    # save the path with the real coordinates to a file (CAN BE IMPROVED)
    # -------------------------------------------------
    with open(savefile_fllpath, "a") as f:
        locs_up_str = []
        for i in locs_up:
            locs_up_str.append(str(i[0]) + ";" + str(i[1]))
        locs_down_str = []
        for i in locs_down:
            locs_down_str.append(str(i[0]) + ";" + str(i[1]))

        f.writelines(
            str(id)
            + ","
            + str(facc_thresh)
            + ","
            + str(smooth_fldir)
            + ",locs_up,"
            + ",".join(locs_up_str)
            + "\n"
        )
        f.writelines(
            str(id)
            + ","
            + str(facc_thresh)
            + ","
            + str(smooth_fldir)
            + ",locs_down,"
            + ",".join(locs_down_str)
            + "\n"
        )

    # TO DO
    # - SAVE TO SHAPEFILE, WHEN IT EXISTS THEN APPEND
    # -------------------------------------------------
    # define schema
    # schema = {
    #     'geometry':'LineString',
    #     'properties':
    #             [
    #             ('id','str'),
    #             ('dir','str'),
    #             ('dist', 'float'),
    #             ('arc_length', 'float'),
    #             ('smoothed', 'int'),
    #             ('facc_thresh', 'int'),
    #             ]
    # }

    # if os.path.exists(savefile_shp):
    #     #open a fiona object and append
    #     lineShp = fiona.open(savefile_shp, mode='a')
    # else:
    #     # open a new fiona object
    #     lineShp = fiona.open(savefile_shp, mode='w', driver='ESRI Shapefile',
    #             schema = schema, crs = dem_allband.crs)

    # save record and close shapefile
    # rowDict = {
    #     'geometry' : {'type':'LineString',
    #                     'coordinates': locs_up},
    #     'properties': {
    #                 'id' : str(id),
    #                 'dir' : 'up',
    #                 'dist' : float(dist_up),
    #                 'arc_length' : float(arc_length_up),
    #                 'smoothed' : int(smooth_fldir),
    #                 'facc_thresh' : int(facc_thresh),
    #             }
    #     }
    # lineShp.write(rowDict)
    # rowDict = {
    #     'geometry' : {'type':'LineString',
    #                     'coordinates': locs_down},
    #     'properties': {
    #                 'id' : str(id),
    #                 'dir' : 'down',
    #                 'dist' : float(dist_down),
    #                 'arc_length' : float(arc_length_down),
    #                 'smoothed' : int(smooth_fldir),
    #                 'facc_thresh' : int(facc_thresh),
    #             }
    #     }
    # lineShp.write(rowDict)
    # lineShp.close()
    # -------------------------------------------------

    if return_path is True:
        return dist_up, dist_down, arc_length_up, arc_length_down, locs_up, locs_down
    else:
        return dist_up, dist_down, arc_length_up, arc_length_down


def calculate_fll_dist():
    pass


if __name__ == "__main__":
    pass
