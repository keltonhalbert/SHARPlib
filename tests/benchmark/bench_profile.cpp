/**
 * \file
 * \brief Benchmarks of thermodynamic, parcel, and layer routines <!--
 * --> over a synthetic convective profile
 *
 * Every benchmark runs at the HRRR (50) and RRFS (66) native level
 * counts and reports items as profile levels processed.
 */
#include <SHARPlib/constants.h>
#include <SHARPlib/layer.h>
#include <SHARPlib/parcel.h>
#include <SHARPlib/thermo.h>
#include <benchmark/benchmark.h>

#include <cmath>
#include <cstddef>
#include <memory>
#include <vector>

struct Profile {
    std::vector<float> pres;
    std::vector<float> hght;
    std::vector<float> tmpk;
    std::vector<float> dwpk;
    std::vector<float> mixr;
    std::vector<float> vtmp;
};

/**
 * \brief Build a deterministic warm-season sounding from 0 to 16 km
 *
 * A well-mixed, moist boundary layer nears saturation at 1 km beneath a
 * 7 K/km free troposphere that is isothermal above 12 km, so a
 * surface parcel has large CAPE. Pressure follows hydrostatically.
 */
static Profile synthetic_profile(const std::ptrdiff_t N) {
    Profile prof;
    prof.pres.resize(N);
    prof.hght.resize(N);
    prof.tmpk.resize(N);
    prof.dwpk.resize(N);
    prof.mixr.resize(N);
    prof.vtmp.resize(N);

    const float dz = 16000.0f / static_cast<float>(N - 1);
    for (std::ptrdiff_t k = 0; k < N; ++k) {
        const float hght = dz * static_cast<float>(k);
        float tmpk, dwpk;
        if (hght <= 1000.0f) {
            tmpk = 303.15f - 0.0098f * hght;
            dwpk = 295.15f - 0.002f * hght;
        } else {
            tmpk = 293.35f - 0.007f * (std::fmin(hght, 12000.0f) - 1000.0f);
            dwpk = tmpk - 0.2f - 0.003f * (hght - 1000.0f);
        }
        prof.hght[k] = hght;
        prof.tmpk[k] = tmpk;
        prof.dwpk[k] = dwpk;
    }

    prof.pres[0] = 100000.0f;
    for (std::ptrdiff_t k = 1; k < N; ++k) {
        const float tmpk_mean = 0.5f * (prof.tmpk[k - 1] + prof.tmpk[k]);
        prof.pres[k] = prof.pres[k - 1] * std::exp(-sharp::GRAVITY * dz /
                                                   (sharp::RDGAS * tmpk_mean));
    }

    for (std::ptrdiff_t k = 0; k < N; ++k) {
        prof.mixr[k] = sharp::mixratio(prof.pres[k], prof.dwpk[k]);
        prof.vtmp[k] = sharp::virtual_temperature(prof.tmpk[k], prof.mixr[k]);
    }
    return prof;
}

template <typename Lft>
static Lft make_lifter() {
    return Lft{};
}

template <>
sharp::lifter_lut<sharp::lifter_cm1>
make_lifter<sharp::lifter_lut<sharp::lifter_cm1>>() {
    // Built once, on first use, outside any timed loop.
    static const auto table =
        std::make_shared<const sharp::lut_data<sharp::lifter_cm1>>(
            sharp::lifter_cm1{});
    return sharp::lifter_lut<sharp::lifter_cm1>(table);
}

static void bench_thetae(benchmark::State& state) {
    const std::ptrdiff_t N = state.range(0);
    const Profile prof = synthetic_profile(N);
    std::vector<float> thetae(N);

    for (auto _ : state) {
        for (std::ptrdiff_t k = 0; k < N; ++k) {
            thetae[k] = sharp::thetae(prof.pres[k], prof.tmpk[k], prof.dwpk[k]);
        }
        benchmark::DoNotOptimize(thetae.data());
        benchmark::ClobberMemory();
    }
    state.SetItemsProcessed(state.iterations() * N);
}

static void bench_virtual_temperature(benchmark::State& state) {
    const std::ptrdiff_t N = state.range(0);
    const Profile prof = synthetic_profile(N);
    std::vector<float> vtmp(N);

    for (auto _ : state) {
        for (std::ptrdiff_t k = 0; k < N; ++k) {
            vtmp[k] = sharp::virtual_temperature(prof.tmpk[k], prof.mixr[k]);
        }
        benchmark::DoNotOptimize(vtmp.data());
        benchmark::ClobberMemory();
    }
    state.SetItemsProcessed(state.iterations() * N);
}

static void bench_buoyancy(benchmark::State& state) {
    const std::ptrdiff_t N = state.range(0);
    const Profile prof = synthetic_profile(N);
    std::vector<float> pcl_vtmp(N);
    std::vector<float> buoy(N);

    sharp::lifter_wobus lifter;
    sharp::Parcel pcl(prof.pres[0], prof.tmpk[0], prof.dwpk[0],
                      sharp::LPL::SFC);
    pcl.lift_parcel(lifter, prof.pres.data(), pcl_vtmp.data(), N);

    for (auto _ : state) {
        sharp::buoyancy(pcl_vtmp.data(), prof.vtmp.data(), buoy.data(), N);
        benchmark::DoNotOptimize(buoy.data());
        benchmark::ClobberMemory();
    }
    state.SetItemsProcessed(state.iterations() * N);
}

template <typename Lft>
static void bench_lift_parcel(benchmark::State& state) {
    const std::ptrdiff_t N = state.range(0);
    const Profile prof = synthetic_profile(N);
    std::vector<float> pcl_vtmp(N);

    auto lifter = make_lifter<Lft>();
    sharp::Parcel pcl(prof.pres[0], prof.tmpk[0], prof.dwpk[0],
                      sharp::LPL::SFC);

    for (auto _ : state) {
        pcl.lift_parcel(lifter, prof.pres.data(), pcl_vtmp.data(), N);
        benchmark::DoNotOptimize(pcl_vtmp.data());
        benchmark::ClobberMemory();
    }
    state.SetItemsProcessed(state.iterations() * N);
}

static void bench_wetbulb_lut(benchmark::State& state) {
    const std::ptrdiff_t N = state.range(0);
    const Profile prof = synthetic_profile(N);
    std::vector<float> wetbulb(N);

    auto lifter = make_lifter<sharp::lifter_lut<sharp::lifter_cm1>>();

    for (auto _ : state) {
        for (std::ptrdiff_t k = 0; k < N; ++k) {
            wetbulb[k] = sharp::wetbulb(lifter, prof.pres[k], prof.tmpk[k],
                                        prof.dwpk[k]);
        }
        benchmark::DoNotOptimize(wetbulb.data());
        benchmark::ClobberMemory();
    }
    state.SetItemsProcessed(state.iterations() * N);
}

static void bench_height_layer(benchmark::State& state) {
    const std::ptrdiff_t N = state.range(0);
    const Profile prof = synthetic_profile(N);

    for (auto _ : state) {
        for (std::ptrdiff_t k = 0; k < N; ++k) {
            sharp::HeightLayer lyr = {prof.hght[0], prof.hght[k]};
            benchmark::DoNotOptimize(lyr);
        }
        benchmark::ClobberMemory();
    }
    state.SetItemsProcessed(state.iterations() * N);
}

static void bench_pressure_layer(benchmark::State& state) {
    const std::ptrdiff_t N = state.range(0);
    const Profile prof = synthetic_profile(N);

    for (auto _ : state) {
        for (std::ptrdiff_t k = 0; k < N; ++k) {
            sharp::PressureLayer lyr = {prof.pres[0], prof.pres[k]};
            benchmark::DoNotOptimize(lyr);
        }
        benchmark::ClobberMemory();
    }
    state.SetItemsProcessed(state.iterations() * N);
}

BENCHMARK(bench_thetae)->Arg(50)->Arg(66);
BENCHMARK(bench_virtual_temperature)->Arg(50)->Arg(66);
BENCHMARK(bench_buoyancy)->Arg(50)->Arg(66);
BENCHMARK_TEMPLATE(bench_lift_parcel, sharp::lifter_wobus)->Arg(50)->Arg(66);
BENCHMARK_TEMPLATE(bench_lift_parcel, sharp::lifter_cm1)->Arg(50)->Arg(66);
BENCHMARK_TEMPLATE(bench_lift_parcel, sharp::lifter_lut<sharp::lifter_cm1>)
    ->Arg(50)
    ->Arg(66);
BENCHMARK(bench_wetbulb_lut)->Arg(50)->Arg(66);
BENCHMARK(bench_height_layer)->Arg(50)->Arg(66);
BENCHMARK(bench_pressure_layer)->Arg(50)->Arg(66);

BENCHMARK_MAIN();
