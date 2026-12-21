/**
 * \file
 * \brief Fire weather parameters
 * \author
 *   Kelton Halbert                  \n
 *   Email: kelton.halbert@noaa.gov  \n
 * \date   2023-05-30
 *
 * Written for the NWS Storm Predidiction Center \n
 * Based on NSHARP routines originally written by
 * John Hart and Rich Thompson at SPC.
 */

#ifndef SHARP_PARAMS_FIRE_H
#define SHARP_PARAMS_FIRE_H

#include <SHARPlib/layer.h>
#include <SHARPlib/parcel.h>
#include <SHARPlib/qc.h>
#include <SHARPlib/winds.h>

#include <cstddef>

namespace sharp {

/**
 * \author Kelton Halber - NSW Storm Prediction Center
 *
 * \brief Computes the equilibrium moisture content for fuel
 *
 * Compute the equilibrium moisture content for fuel as in
 * Simard (1968).
 *
 * \param temperature   (K)
 * \param rel_humidity  (fraction)
 *
 * \return EMC (fraction)
 */
[[nodiscard]] float equilibrium_moisture_content(float temperature,
                                                 float rel_humidity);

/**
 * \author Kelton Halbert - NWS Storm Prediction Center
 *
 * \brief Compute the Fosberg fire-weather index
 *
 * Compute the Fosberg Fire-Weather Index (FWWI) as in
 * Fosberg (1978).
 *
 * \param temperature    (K)
 * \param rel_humidity   (fraction, unitless)
 * \param wind_speed     (m/s)
 *
 * \return Fosberg Fire-Weather Index
 *
 */
[[nodiscard]] float fosberg_fire_index(float temperature, float rel_humidity,
                                       float wind_speed);

/**
 * \author Kelton Halbert - NWS Storm Prediction Center
 *
 * \brief Computes a fire plume parcel's potential temperature.
 *
 * Compute the potential temperature of a hypothetical fire plume, as in
 * Tory et al. 2018. Beta is the plume buoyancy factor, with zero implying
 * complete dilution to the environment. Useful values are deemed to be
 * between 0 and 1e-1, though most realistic fires are with beta < 1e-2.
 * Theta_env is usually some sort of mixed/boundary-layer mean value of
 * potential temperature.
 *
 * References:
 * https://journals.ametsoc.org/view/journals/mwre/146/8/mwr-d-17-0377.1.xml
 *
 * \param theta_env                     (K)
 * \param beta                          (unitless)
 *
 * \return Plume potential temperature  (K)
 */
[[nodiscard]] float pft_plume_potential_temperature(float theta_env,
                                                    float beta);

/**
 * \author Kelton Halbert - NWS Storm Prediction Center
 *
 * \brief Computes a fire plume parcel's mixing ratio.
 *
 * Compute the mixing ratio of a hypothetical fire plume, as in
 * Tory et al. 2018. Beta is the plume buoyancy factor, with zero
 * implying complete dilution to the environment. Useful values are
 * deemed to be between 0 and 1e-1, though most realistic fires are
 * with beta < 1e-2. Theta_env and mixr_env are typically averaged
 * values within some sort of mixed/boundary-layer. Phi is the fire
 * moisture to potential temperature increment ratio.
 *
 * References:
 * Tory et al. 2018:
 * https://journals.ametsoc.org/view/journals/mwre/146/8/mwr-d-17-0377.1.xml
 *
 * \param theta_env             (K)
 * \param mixr_env              (kg/kg)
 * \param beta                  (unitless)
 * \param phi                   (kg/(kg*K))
 *
 * \return Plume mixing ratio   (kg/kg)
 */
[[nodiscard]] float pft_plume_mixratio(float theta_env, float mixr_env,
                                       float beta, float phi);

/**
 * \author Kelton Halbert - NWS Storm Prediction Center
 *
 * \brief Computes the Pyrocumulonimbus Firepower Threshold (PFT)
 *
 * Computes the Pyrocumulonimbus Firepower Threshold (PFT), or the minimum
 * amount of firepower required to generate pyrocumulonimbus clouds for a
 * given atmospheric profile. Reqires a PressureLayer to define a mixing layer
 * used to average values of potential temperature, mixing ratio, and wind
 * speed. The beta increment determines how to vary the plume buoyancy factor,
 * with smaller values resulting in more iteration steps. Phi is the fire
 * moisture to potential temperature increment ratio.
 *
 * Default values for beta_incr and phi are 0.005 and 6.67e-5, respectively.
 *
 * By default, this routine returns sharp::MISSING if the mixing layer mean
 * potential temperature, mixing ratio, or wind speed is sharp::MISSING, or
 * if the potential temperature is sharp::MISSING at the LFC or at the other
 * level the PFT formula uses.
 *
 * References:
 * Tory et al. 2018:
 * https://journals.ametsoc.org/view/journals/mwre/146/8/mwr-d-17-0377.1.xml
 *
 * Tory et al. 2021:
 * https://journals.ametsoc.org/view/journals/wefo/36/2/WAF-D-20-0027.1.xml
 *
 * \param lifter                                (e.g. CM1, Wobus)
 * \param mix_layer                             {bottom, top}
 * \param pressure                              (Pa)
 * \param height                                (meters)
 * \param temperature                           (K)
 * \param mixratio                              (kg/kg)
 * \param virtemp                               (K)
 * \param uwin                                  (m/s)
 * \param vwin                                  (m/s)
 * \param potential_temperature                 (K)
 * \param pcl_vtmpk_arr                         (K)
 * \param pcl_buoy_arr                          (K)
 * \param N                                     (length of arrays)
 * \param pcl                                   A fire parcel to return
 * \param phi                                   (kg/(kg*K))
 * \param beta_incr                             (unitless)
 *
 * \return Pyrocumulonimbus Firepower Threshold (W)
 */
template <typename Lifter>
[[nodiscard]] float pyrocumulonimbus_firepower_threshold(
    Lifter& lifter, PressureLayer mix_layer, const float pressure[],
    const float height[], const float temperature[], const float mixratio[],
    const float virtemp[], const float uwin[], const float vwin[],
    const float potential_temperature[], float pcl_vtmpk_arr[],
    float pcl_buoy_arr[], std::ptrdiff_t N, Parcel* pcl = nullptr,
    float phi = 6.67e-5, float beta_incr = 0.005) {
    float mean_theta =
        layer_mean(mix_layer, pressure, potential_temperature, N);
    float mean_mixr = layer_mean(mix_layer, pressure, mixratio, N);
    WindComponents mean_uv =
        mean_wind(mix_layer, pressure, uwin, vwin, N, false);
    float mean_wspd = sharp::vector_magnitude(mean_uv.u, mean_uv.v);
    float pres_sfc = pressure[0];

    const auto no_pft = [pcl_vtmpk_arr, pcl_buoy_arr, N, pcl]() -> float {
        std::fill_n(&pcl_vtmpk_arr[0], N, sharp::MISSING);
        std::fill_n(&pcl_buoy_arr[0], N, sharp::MISSING);
        if (pcl) *pcl = Parcel();
        return MISSING;
    };
#ifndef NO_QC
    if (is_missing(mean_theta) || is_missing(mean_mixr) ||
        is_missing(mean_wspd)) {
        return no_pft();
    }
#endif

    float beta_max = 0.1f;
    int max_steps = static_cast<int>(beta_max / beta_incr);
    int lo_step = 0;
    int hi_step = max_steps;

    bool found = false;
    Parcel candidate_pcl;
    float delta_theta = 0.0f;
    float candidate_z_fc = sharp::MISSING;

    while (lo_step <= hi_step) {
        int mid_step = lo_step + (hi_step - lo_step) / 2;
        float beta_val = mid_step * beta_incr;

        float eql_tmpk = 999.0;
        float plume_theta =
            pft_plume_potential_temperature(mean_theta, beta_val);
        float plume_mixr =
            pft_plume_mixratio(mean_theta, mean_mixr, beta_val, phi);

        float plume_tmpk = theta(THETA_REF_PRESSURE, plume_theta, pres_sfc);
        float plume_dwpk = temperature_at_mixratio(plume_mixr, pres_sfc);

        Parcel fire_pcl = Parcel(pres_sfc, plume_tmpk, plume_dwpk, LPL::USR);
        fire_pcl.lift_parcel(lifter, pressure, pcl_vtmpk_arr, N);
        buoyancy(pcl_vtmpk_arr, virtemp, pcl_buoy_arr, N);
        fire_pcl.cape_cinh(pressure, height, pcl_buoy_arr, N);

        if (fire_pcl.eql_pressure != MISSING) {
            eql_tmpk = interp_pressure(fire_pcl.eql_pressure, pressure,
                                       temperature, N);
        }

        if ((fire_pcl.cinh >= -sharp::TOL) && (fire_pcl.cape > 0) &&
            (eql_tmpk <= 253.15f)) {
            found = true;
            candidate_pcl = fire_pcl;
            hi_step = mid_step - 1;
        } else {
            lo_step = mid_step + 1;
        }
    }

    if (!found) return no_pft();

    candidate_z_fc =
        interp_pressure(candidate_pcl.lfc_pressure, pressure, height, N);
    float theta_fc = interp_pressure(candidate_pcl.lfc_pressure, pressure,
                                     potential_temperature, N);

    constexpr float beta_prime = 0.4;
    constexpr float alpha_prime = 0.32;
    const float big_const =
        (PI * CP_DRYAIR) *
        std::pow((beta_prime / (1 + (alpha_prime * beta_prime))), 2.0f);

    float pres_pl_c = ((candidate_pcl.lfc_pressure - candidate_pcl.pres) /
                       (1 + (alpha_prime * beta_prime))) +
                      pres_sfc;
    float theta_pl_c =
        sharp::interp_pressure(pres_pl_c, pressure, potential_temperature, N);
#ifndef NO_QC
    if ((theta_fc == MISSING) || (theta_pl_c == MISSING)) return no_pft();
#endif
    float z_fc = candidate_z_fc - height[0];
    delta_theta = theta_fc - mean_theta;
    float rho = (pres_pl_c / (sharp::RDGAS * theta_pl_c)) *
                std::pow(sharp::THETA_REF_PRESSURE / pres_pl_c, sharp::ROCP);
    float PFT = big_const * rho * (z_fc * z_fc) * mean_wspd * delta_theta;

    if (pcl) *pcl = candidate_pcl;
    return std::max(PFT, 0.0f);
}

/// @cond DOXYGEN_IGNORE

extern template float pyrocumulonimbus_firepower_threshold<lifter_wobus>(
    lifter_wobus& lifter, PressureLayer mix_layer, const float pressure[],
    const float height[], const float temperature[], const float mixratio[],
    const float virtemp[], const float uwin[], const float vwin[],
    const float potential_temperature[], float pcl_vtmpk_arr[],
    float pcl_buoy_arr[], std::ptrdiff_t N, Parcel* pcl, float phi,
    float beta_incr);

extern template float pyrocumulonimbus_firepower_threshold<lifter_cm1>(
    lifter_cm1& lifter, PressureLayer mix_layer, const float pressure[],
    const float height[], const float temperature[], const float mixratio[],
    const float virtemp[], const float uwin[], const float vwin[],
    const float potential_temperature[], float pcl_vtmpk_arr[],
    float pcl_buoy_arr[], std::ptrdiff_t N, Parcel* pcl, float phi,
    float beta_incr);

extern template float
pyrocumulonimbus_firepower_threshold<lifter_lut<lifter_wobus>>(
    lifter_lut<lifter_wobus>& lifter, PressureLayer mix_layer,
    const float pressure[], const float height[], const float temperature[],
    const float mixratio[], const float virtemp[], const float uwin[],
    const float vwin[], const float potential_temperature[],
    float pcl_vtmpk_arr[], float pcl_buoy_arr[], std::ptrdiff_t N, Parcel* pcl,
    float phi, float beta_incr);

extern template float
pyrocumulonimbus_firepower_threshold<lifter_lut<lifter_cm1>>(
    lifter_lut<lifter_cm1>& lifter, PressureLayer mix_layer,
    const float pressure[], const float height[], const float temperature[],
    const float mixratio[], const float virtemp[], const float uwin[],
    const float vwin[], const float potential_temperature[],
    float pcl_vtmpk_arr[], float pcl_buoy_arr[], std::ptrdiff_t N, Parcel* pcl,
    float phi, float beta_incr);

/// @endcond

}  // namespace sharp

#endif  // SHARP_PARAMS_FIRE_H
