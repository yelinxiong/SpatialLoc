"""Quantify single-cell edge and interior signal from label images."""
import numpy as np
import pandas as pd

def edge_masks(labels, nuclei, top=None, bottom=None):
    """Four-neighbor inner boundary, including label contacts; optional stripe halos."""
    labels, nuclei = np.asarray(labels), np.asarray(nuclei)
    if labels.ndim != 2 or labels.shape != nuclei.shape:
        raise ValueError('Cell/nuclear grids differ')
    boundary = whole_cell_edge_mask(labels, top, bottom)
    cytoplasm = (labels > 0) & (nuclei == 0)
    return cytoplasm & boundary, cytoplasm & ~boundary


def whole_cell_edge_mask(labels, top=None, bottom=None):
    """Geometric inner edge without excluding nuclear-tagged pixels."""
    labels=np.asarray(labels)
    if labels.ndim!=2:raise ValueError('Cell labels must be a 2-D grid')
    padded=np.pad(labels,1)
    if top is not None:padded[0,1:-1]=top
    if bottom is not None:padded[-1,1:-1]=bottom
    boundary=np.zeros(labels.shape,bool)
    for neighbor in (padded[:-2,1:-1],padded[2:,1:-1],padded[1:-1,:-2],padded[1:-1,2:]):
        boundary|=labels!=neighbor
    return (labels>0)&boundary


def nonedge_metrics(whole_sum, whole_valid, whole_total, edge_sum, edge_pixels, cell_pixels):
    """Compare native edge mean with all remaining cell pixels, including nuclei."""
    whole_sum,whole_valid,whole_total,edge_sum,edge_pixels,cell_pixels=np.broadcast_arrays(
        *[np.asarray(x,dtype=float) for x in (whole_sum,whole_valid,whole_total,edge_sum,edge_pixels,cell_pixels)])
    if np.any(edge_pixels<0) or np.any(edge_pixels>cell_pixels):raise ValueError('Edge pixel counts exceed cell area')
    nonedge_pixels=cell_pixels-edge_pixels
    nonedge_sum=whole_sum-edge_sum
    complete = ((whole_valid == whole_total) & (whole_total == cell_pixels)
                & np.isfinite(edge_sum) & np.isfinite(whole_sum)
                & (edge_sum >= 0) & (nonedge_sum >= 0))
    edge_mean=np.divide(edge_sum,edge_pixels,out=np.full(edge_sum.shape,np.nan),where=complete&(edge_pixels>0))
    nonedge_mean=np.divide(nonedge_sum,nonedge_pixels,out=np.full(nonedge_sum.shape,np.nan),where=complete&(nonedge_pixels>0))
    ratio=np.divide(edge_mean,nonedge_mean,out=np.full(edge_mean.shape,np.nan),where=complete&(edge_pixels>0)&(nonedge_pixels>0)&(nonedge_mean>0))
    reason=np.full(whole_sum.shape,'valid',dtype=object)
    reason[~complete]='invalid_source_pixels'
    reason[complete&(edge_pixels==0)]='edge_empty'
    reason[complete&(edge_pixels>0)&(nonedge_pixels==0)]='nonedge_empty'
    reason[complete&(edge_pixels>0)&(nonedge_pixels>0)&(nonedge_mean==0)&(edge_mean==0)]='both_zero'
    reason[complete&(edge_pixels>0)&(nonedge_pixels>0)&(nonedge_mean==0)&(edge_mean>0)]='nonedge_zero'
    return edge_mean,nonedge_mean,ratio,reason


def relative_metrics(edge, cytoplasm):
    edge, cytoplasm = np.asarray(edge, float), np.asarray(cytoplasm, float)
    if (edge < 0).any() or (cytoplasm < 0).any():
        raise ValueError("Expected nonnegative compartment means")
    measurable = np.isfinite(edge) & np.isfinite(cytoplasm)
    ratio = np.divide(edge, cytoplasm, out=np.full(edge.shape, np.nan), where=measurable & (cytoplasm > 0))
    fraction = np.divide(edge, edge+cytoplasm, out=np.full(edge.shape, np.nan), where=measurable & (edge+cytoplasm > 0))
    reason = np.where(~measurable, 'region_missing', np.where((edge == 0) & (cytoplasm == 0), 'both_zero',
                      np.where(cytoplasm == 0, 'cytoplasm_zero', '')))
    return ratio, fraction, reason


def quantify(labels, nuclei, image, threshold):
    """Measure one marker on aligned cell and nuclear masks."""
    if any(np.ma.isMaskedArray(a) for a in (labels, nuclei, image, threshold)):
        raise ValueError("Use explicit labels and fill masked intensities with NaN")
    labels, nuclei, image = np.asarray(labels), np.asarray(nuclei), np.asarray(image,float)
    if (image < 0).any():
        raise ValueError("Expected nonnegative intensity values")
    if labels.shape != image.shape or np.ndim(threshold) != 0 or not np.isfinite(threshold):
        raise ValueError("Check image grid and threshold")
    for a in (labels,nuclei):
        if a.dtype.kind not in 'uib' or (a<0).any():
            raise ValueError("Nonnegative integer labels required")
    edge, inside = edge_masks(labels,nuclei)
    keep = labels>0
    ids, index = np.unique(labels[keep], return_inverse=True)
    index = index.ravel()
    out = pd.DataFrame({'cell_id':ids})
    foreground = image[keep]
    for key, region in [('edge',edge),('interior',inside),('nucleus',nuclei>0),('whole',keep)]:
        use = region[keep]
        values = foreground[use]
        group = index[use]
        def count(w=None):
            return np.bincount(group, weights=w, minlength=len(ids))
        n = count()
        ok = (n>0) & (count(~np.isfinite(values))==0)
        out[key+'_px'] = n
        for suffix, w in [('mean',values),('coverage',values>=threshold)]:
            out[key+'_'+suffix] = np.divide(count(w),n,out=np.full(len(n),np.nan),where=ok)
    out['ratio'],out['fraction'],out['reason'] = relative_metrics(out.edge_mean,out.interior_mean)
    return out
