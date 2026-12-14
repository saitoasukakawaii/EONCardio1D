"""Exact piecewise-linear spatial metrics on a predeclared physical interval.
No fitted shifts, peak alignment, boundary extrapolation or normalized-axis tricks.
"""
import numpy as np


def compare_spatial(xr,yr,xs,ys,xmin,xmax):
    def trace(x,y):
        x,y=np.asarray(x,dtype=float),np.asarray(y,dtype=float)
        if x.ndim!=1 or y.shape!=x.shape or len(x)<2 or not np.isfinite(x).all() or not np.isfinite(y).all() or np.any(np.diff(x)<=0):
            raise ValueError('invalid spatial trace')
        if x[0]>xmin or x[-1]<xmax:raise ValueError('declared interval not covered; no extrapolation')
        return x,y
    if not np.isfinite([xmin,xmax]).all() or xmax<=xmin:raise ValueError('invalid spatial interval')
    xr,yr=trace(xr,yr);xs,ys=trace(xs,ys)
    x=np.unique(np.r_[xmin,xmax,xr[(xr>xmin)&(xr<xmax)],xs[(xs>xmin)&(xs<xmax)]])
    r,s=np.interp(x,xr,yr),np.interp(x,xs,ys);e=s-r;dx=np.diff(x)
    squared=lambda v:float(np.sum(dx*(v[:-1]**2+v[:-1]*v[1:]+v[1:]**2)/3))
    integral=lambda v:float(np.sum(dx*(v[:-1]+v[1:])/2))
    rmse=float(np.sqrt(squared(e)/(xmax-xmin)));norm=squared(r);span=np.ptp(r)
    return {'rmse_si':rmse,'relative_l2':float(np.sqrt(squared(e)/norm)) if norm>0 else None,
            'nrmse_pulse':float(rmse/span) if span>0 else None,'max_error_si':float(np.max(np.abs(e))),
            'signed_integral_error_si_m':integral(e),'peak_location_error_m':float(x[np.argmax(s)]-x[np.argmax(r)])}
