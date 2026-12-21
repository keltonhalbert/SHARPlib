/**
 * \file
 * \brief Routines used to compute kinematic attributes and indices<!--
 * --> of vertical sounding profiles
 * \author
 *   Kelton Halbert                  \n
 *   Email: kelton.halbert@noaa.gov  \n
 * \date   2022-10-13
 *
 * Written for the NWS Storm Predidiction Center \n
 * Based on NSHARP routines originally written by
 * John Hart and Rich Thompson at SPC.
 */
#include <SHARPlib/constants.h>
#include <SHARPlib/interp.h>
#include <SHARPlib/layer.h>
#include <SHARPlib/winds.h>

#include <cmath>
#include <cstddef>

#include "SHARPlib/algorithms.h"

namespace sharp {

float u_component(float wind_speed, float wind_direction) {
#ifndef NO_QC
    if ((wind_direction == MISSING) || (wind_speed == MISSING)) return MISSING;
#endif
    wind_direction *= (PI / 180.0f);
    return -1.0f * wind_speed * std::sin(wind_direction);
}

float v_component(float wind_speed, float wind_direction) {
#ifndef NO_QC
    if ((wind_direction == MISSING) || (wind_speed == MISSING)) return MISSING;
#endif
    wind_direction *= (PI / 180.0f);
    return -1.0f * wind_speed * std::cos(wind_direction);
}

float vector_angle(float u_comp, float v_comp) {
#ifndef NO_QC
    if ((u_comp == MISSING) || (v_comp == MISSING)) return MISSING;
#endif
    if ((u_comp == 0) && (v_comp == 0)) return 0;

    float wind_direction =
        std::atan2(-1.0f * u_comp, -1.0f * v_comp) * (180.0f / PI);
    if (wind_direction < 0) wind_direction += 360.0f;
    if (wind_direction < TOL) wind_direction = 0;
    return wind_direction;
}

float vector_magnitude(float u_comp, float v_comp) {
#ifndef NO_QC
    if ((u_comp == MISSING) || (v_comp == MISSING)) return MISSING;
#endif
    return std::sqrt((u_comp * u_comp) + (v_comp * v_comp));
}

float vector_magnitude_precise(float u_comp, float v_comp) {
#ifndef NO_QC
    if ((u_comp == MISSING) || (v_comp == MISSING)) return MISSING;
#endif
    return std::hypot(u_comp, v_comp);
}

WindVector components_to_vector(float u_comp, float v_comp) {
    const float wind_speed = vector_magnitude(u_comp, v_comp);
    const float wind_direction = vector_angle(u_comp, v_comp);

    return {wind_speed, wind_direction};
}

WindVector components_to_vector(WindComponents comp) {
    const float wind_speed = vector_magnitude(comp.u, comp.v);
    const float wind_direction = vector_angle(comp.u, comp.v);

    return {wind_speed, wind_direction};
}

WindComponents vector_to_components(float wind_speed, float wind_direction) {
#ifndef NO_QC
    if ((wind_direction == MISSING) || (wind_speed == MISSING))
        return {MISSING, MISSING};
#endif
    wind_direction *= (PI / 180.0f);
    const float u_comp = -1.0f * wind_speed * std::sin(wind_direction);
    const float v_comp = -1.0f * wind_speed * std::cos(wind_direction);

    return {u_comp, v_comp};
}

WindComponents vector_to_components(WindVector vect) {
#ifndef NO_QC
    if ((vect.speed == MISSING) || (vect.direction == MISSING))
        return {MISSING, MISSING};
#endif
    const float wind_direction = vect.direction * (PI / 180.0f);
    const float u_comp = -1.0f * vect.speed * std::sin(wind_direction);
    const float v_comp = -1.0f * vect.speed * std::cos(wind_direction);

    return {u_comp, v_comp};
}

WindComponents mean_wind(PressureLayer layer, const float pressure[],
                         const float u_wind[], const float v_wind[],
                         const std::ptrdiff_t N, const bool weighted) {
#ifndef NO_QC
    if ((layer.bottom == MISSING) || (layer.top == MISSING))
        return {MISSING, MISSING};
#endif

    if (layer.bottom > pressure[0]) layer.bottom = pressure[0];
    if (layer.top < pressure[N - 1]) layer.top = pressure[N - 1];

    LayerIndex idx = get_layer_index(layer, pressure, N);

    float u_lyr_bot = interp_pressure(layer.bottom, pressure, u_wind, N);
    float v_lyr_bot = interp_pressure(layer.bottom, pressure, v_wind, N);
    float u_lyr_top = interp_pressure(layer.top, pressure, u_wind, N);
    float v_lyr_top = interp_pressure(layer.top, pressure, v_wind, N);

#ifndef NO_QC
    if ((u_lyr_bot == MISSING) || (v_lyr_bot == MISSING) ||
        (u_lyr_top == MISSING) || (v_lyr_top == MISSING)) {
        return {MISSING, MISSING};
    }
#endif

    float u_integ = 0.0f;
    float v_integ = 0.0f;
    float w_integ = 0.0f;
    float dummy_w = 0.0f;

    float p_prev = layer.bottom;
    float u_prev = u_lyr_bot;
    float v_prev = v_lyr_bot;

    for (std::ptrdiff_t k = idx.kbot; k <= idx.ktop; ++k) {
#ifndef NO_QC
        if ((u_wind[k] == MISSING) || (v_wind[k] == MISSING)) {
            continue;
        }
#endif
        const float p_curr = pressure[k];
        const float u_curr = u_wind[k];
        const float v_curr = v_wind[k];

        if (weighted) {
            u_integ += _integ_trapz(u_curr * p_curr, u_prev * p_prev, p_curr,
                                    p_prev, dummy_w, false);
            v_integ += _integ_trapz(v_curr * p_curr, v_prev * p_prev, p_curr,
                                    p_prev, dummy_w, false);
            w_integ +=
                _integ_trapz(p_curr, p_prev, p_curr, p_prev, dummy_w, false);
        } else {
            u_integ +=
                _integ_trapz(u_curr, u_prev, p_curr, p_prev, w_integ, true);
            v_integ +=
                _integ_trapz(v_curr, v_prev, p_curr, p_prev, dummy_w, false);
        }

        p_prev = p_curr;
        u_prev = u_curr;
        v_prev = v_curr;
    }

    {
        if (weighted) {
            u_integ += _integ_trapz(u_lyr_top * layer.top, u_prev * p_prev,
                                    layer.top, p_prev, dummy_w, false);
            v_integ += _integ_trapz(v_lyr_top * layer.top, v_prev * p_prev,
                                    layer.top, p_prev, dummy_w, false);
            w_integ += _integ_trapz(layer.top, p_prev, layer.top, p_prev,
                                    dummy_w, false);
        } else {
            u_integ += _integ_trapz(u_lyr_top, u_prev, layer.top, p_prev,
                                    w_integ, true);
            v_integ += _integ_trapz(v_lyr_top, v_prev, layer.top, p_prev,
                                    dummy_w, false);
        }
    }

    return {u_integ / w_integ, v_integ / w_integ};
}

/// @cond DOXYGEN_IGNORE

template WindComponents max_wind<PressureLayer>(PressureLayer lyr,
                                                const float coordinate[],
                                                const float u_wind[],
                                                const float v_wind[],
                                                const std::ptrdiff_t N);

template WindComponents max_wind<HeightLayer>(HeightLayer lyr,
                                              const float coordinate[],
                                              const float u_wind[],
                                              const float v_wind[],
                                              const std::ptrdiff_t N);

template WindComponents wind_shear<PressureLayer>(PressureLayer layer,
                                                  const float coord[],
                                                  const float u_wind[],
                                                  const float v_wind[],
                                                  const std::ptrdiff_t N);

template WindComponents wind_shear<HeightLayer>(HeightLayer layer,
                                                const float coord[],
                                                const float u_wind[],
                                                const float v_wind[],
                                                const std::ptrdiff_t N);

template float helicity<PressureLayer>(
    PressureLayer layer, WindComponents storm_motion, const float coord[],
    const float u_wind[], const float v_wind[], const std::ptrdiff_t N);

template float helicity<HeightLayer>(HeightLayer layer,
                                     WindComponents storm_motion,
                                     const float coord[], const float u_wind[],
                                     const float v_wind[],
                                     const std::ptrdiff_t N);

/// @endcond

}  // end namespace sharp
