// Cardinal temperature model (CTM), scalar version
// Used directly by rates_cpp() (for speed), and by CTM_cpp() (not exported, call as ABM:::CTM_cpp() from R,
// e.g., to plot the temperature response of a microbial group)

#ifndef ABM_CTM_H
#define ABM_CTM_H

#include <cmath>

inline double ctm1(double tt, double top, double tmin, double tmax, double yopt) {

  double y;

  if (top - tmin < (tmax - tmin) / 2) {
    y = yopt * ((tt - tmin) * std::pow(tt - tmax, 2)) /
      ((top - tmax) * ((top - tmax) * (tt - top) -
      (top - tmin) * (top + tmax - 2 * tt)));
  } else {
    y = yopt * ((tt - tmax) * std::pow(tt - tmin, 2)) /
      ((top - tmin) * ((top - tmin) * (tt - top) -
      (top - tmax) * (top + tmin - 2 * tt)));
  }

  if (y < 0) y = 0;
  if (tt <= tmin || tt >= tmax) y = 0;

  return y;
}

// CTM with a low-temperature tail: above ttail the plain CTM; below ttail the curve leaves the CTM and declines to
// zero at 0 deg C (273.15 K) with an exponential (Q10) shape, shifted so that it reaches zero there:
//   y = CTM(ttail) * (Q^((tt - ttail)/10) - Q^((T0 - ttail)/10)) / (1 - Q^((T0 - ttail)/10)),  T0 = 273.15 K
// for T0 < tt < ttail, y = 0 at and below T0. Continuous at ttail and strictly increasing from T0 up to top (for
// tmin < ttail < top). Larger tail_Q10 = more convex tail (steeper just below ttail, less activity near 0 deg C);
// tail_Q10 -> 1 gives a linear tail. No tail (plain CTM) if ttail <= tmin (default ttail = -Inf).
inline double ctm_tail(double tt, double top, double tmin, double tmax, double yopt,
                       double ttail, double tail_Q10) {
  const double T0 = 273.15;
  if (ttail <= tmin || ttail <= T0 || tt >= ttail) return ctm1(tt, top, tmin, tmax, yopt);
  if (tt <= T0) return 0.0;
  double y_tail = ctm1(ttail, top, tmin, tmax, yopt);
  if (std::fabs(tail_Q10 - 1.0) < 1e-9) return y_tail * (tt - T0) / (ttail - T0);
  double q0 = std::pow(tail_Q10, (T0 - ttail) / 10.0);
  return y_tail * (std::pow(tail_Q10, (tt - ttail) / 10.0) - q0) / (1.0 - q0);
}

#endif
