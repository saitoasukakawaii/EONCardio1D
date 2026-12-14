"""Exact piecewise-linear spatial metrics on a predeclared physical interval.
Optional one-sided DG reference traces; no fitted shifts or extrapolation.
"""
import numpy as np


def compare_spatial(xr, yr, xs, ys, xmin, xmax, *, reference_dg=False):
    def trace(x, y, dg):
        x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
        if x.ndim != 1 or y.shape != x.shape or len(x) < 2 or not np.isfinite(x).all() or not np.isfinite(y).all():
            raise ValueError('invalid spatial trace')
        dx = np.diff(x)
        if (np.any(dx < 0) or (not dg and np.any(dx == 0)) or
            dx[0] == 0 or dx[-1] == 0 or np.any((dx[:-1] == 0) & (dx[1:] == 0))):
            raise ValueError('invalid spatial trace or DG interface')
        if x[0] > xmin or x[-1] < xmax:
            raise ValueError('declared interval not covered; no extrapolation')
        return x, y
    if not np.isfinite([xmin, xmax]).all() or xmax <= xmin:
        raise ValueError('invalid spatial interval')
    xr, yr = trace(xr, yr, reference_dg)
    xs, ys = trace(xs, ys, False)
    x = np.unique(np.r_[xmin, xmax, xr[(xr > xmin) & (xr < xmax)], xs[(xs > xmin) & (xs < xmax)]])
    l, r = x[:-1], x[1:]
    h = r-l
    def segment(x, y):
        # Select the trace just to the right of l. The value at r is the
        # left limit of this same segment, not the next element's right trace.
        i = np.searchsorted(x, l, side='right')-1
        if np.any(i < 0) or np.any(i >= len(x)-1) or np.any(x[i+1] < r) or np.any(x[i+1] <= x[i]):
            raise ValueError('invalid interpolation interval')
        m = (y[i+1]-y[i])/(x[i+1]-x[i])
        return y[i]+m*(l-x[i]), y[i]+m*(r-x[i])
    a,b=segment(xr,yr); c,d=segment(xs,ys); e,f=c-a,d-b
    squared=lambda u,v:float(np.sum(h*(u*u+u*v+v*v)/3))
    integral=lambda u,v:float(np.sum(h*(u+v)/2))
    rmse=float(np.sqrt(squared(e,f)/(xmax-xmin)));norm=squared(a,b)
    span=float(max(a.max(),b.max())-min(a.min(),b.min()))
    coords=np.column_stack((l,r)).ravel()
    peak=lambda u,v:float(coords[np.argmax(np.column_stack((u,v)).ravel())])
    return {'rmse_si':rmse,'relative_l2':float(np.sqrt(squared(e,f)/norm)) if norm>0 else None,
            'nrmse_pulse':rmse/span if span>0 else None,'max_error_si':float(max(np.max(np.abs(e)),np.max(np.abs(f)))),
            'signed_integral_error_si_m':integral(e,f),'peak_location_error_m':peak(c,d)-peak(a,b)}
