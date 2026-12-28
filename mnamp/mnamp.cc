#include <functional>
#include <lv2/core/lv2.h>
#include "../common/onepole.h"

namespace mnamp {

    namespace curves {
        template<typename type> type f0(type x, type level=0.0) {
            return x;
        }
        template<typename type> type f1(type x, type level=0.0) {
            return (2.+level)*x/(1.+level)-x*std::abs(x)/(1.+level);
        }
        template<typename type> type f2(type x, type level=0.0) {
            return (3.+level)*x/(2.+level)-x*x*x/(2.+level);
        }
        template<typename type>
        std::function<type(type, type)> combine(std::function<type(type, type)> const & below,
                     std::function<type(type, type)> const & above, std::function<type(void)> const & threshold) {
            return [below, above, &threshold](type x, type level=0.0) {
                type t = 0.5*(1.0 + x) * threshold(); return (1.0-t)*below(x, level)+t*above(x, level);
            };
        }
        template <typename type>
        std::function<type(type, type)> invert(std::function<type(type, type)> const & f) {
            return [f](type x, type level=0.0) {
                x = -x;
                type y = f(x, level);
                y = -y;
                return y;
            };
        }
    };

    template <typename type> type clip(type const x, type const min, type const max) {
        if (x < min) {
            return min;
        }
        if (x > max) {
            return max;
        }
        return x;
    }

    template <typename type> type softo(type const x, type const p) {
        type const abs_x = std::abs(x);
        if (abs_x <= 1.0)
            return x / std::pow(1.0 + std::pow(abs_x, p), (1.0 / p));
        else
            return math::sgn(x) * std::pow(1.0 + std::pow(abs_x, -p), (-1.0 / p));
    }
    template <typename type> type tanh(type const x, type const p) {
        return std::tanh(x);
    }

    template <typename type> type soft(type const x, type const lim = 1.0, type const p = 1.0, std::function<type(type, type)> const curve = tanh<type>) {
        type const mu = curve(1.0 / lim, p) * lim;
        return curve(x / (mu), p) * (mu);
    }

    template <typename type>
    class Limit
    {
    private:
        OnePole<type> lowpass;
        OnePole<type> gain;
    public:
        Limit() {
            lowpass.setparams(0.5, 1.0, 1.0);
            gain.setparams(0.5, 1.0, 1.0);
        }
        type process(type const x) {
            type gain_ = 1.0;
            if (std::abs(x) > 1.0) {
                gain_ = std::fmin<type>(gain.pass(), 1.0 / std::abs(x));
            }
            type y = gain_ * x;
            lowpass.process(x);
            if (std::abs(lowpass.pass()) <= 0.0) {
                gain.process(1.0);
            }
            else {
                gain.process(gain_);
            }
            return y;
        }
        void set_lowpass_params(type k, type q, type sr) {
            lowpass.setparams(k, q, sr);
        }
        void set_gain_params(type k, type q, type sr) {
            gain.setparams(k, q, sr);
        }
    };

    template <typename type>
    class Stage
    {
    private:
        type gain;
        type diff[4u] = {0.0, 0.0, 0.0, 0.0};
        type filt[2u] = {0.0, 0.0};
        type y = 0.0;
        type const L[5u] = {1.0, 2.0, 4.0, 8.0, 16.0};
        type alpha = std::exp(-2.0 * M_PI * 0.40);
        type beta = 1.0 - alpha;
        type sp = 0.525;
        type enhance = 1.27;
        std::function<type(type, type)> curve = curves::f2<type>;
    public:
        Stage() {
        }
        type process(type const x) {
            auto const curve = softo<type>;
            type t = filt[0] * alpha + x * beta;
            type d0, d1, d2, d3, d4;
            filt[0] = t;
            d0 = this->curve(soft<type>(t * gain, 1.0, sp, curve), 0.500);
            d1 = d0 - diff[0];
            d2 = d1 - diff[1];
            d3 = d2 - diff[2];
            d4 = d3 - diff[3];
            d4 = soft<type>(d4, L[4], sp, curve);
            d3 = diff[3] + d4;
            d3 = soft<type>(d3, L[3], sp, curve);
            d2 = diff[2] + d3;
            d2 = soft<type>(d2, L[2], sp, curve);
            d1 = diff[1] + d2;
            d1 = soft<type>(d1, L[1], sp, curve);
            d0 = diff[0] + d1;
            d0 = soft<type>(d0, L[0], sp, curve);
            t = filt[1] * alpha + d0 * beta;
            filt[1] = t;
            d0 = (d0 - t) * enhance + t;
            d0 = d0 / enhance;
            diff[0] = d0;
            diff[1] = d1;
            diff[2] = d2;
            diff[3] = d3;
            return d0;
        }
        void set_gain(type const g) {
            gain = g;
        }
        void set_alpha(type const a) {
            alpha = a;
        }
        void set_beta(type const b) {
            beta = b;
        }
        void set_alphabeta(type const a) {
            alpha = std::exp(-2.0 * M_PI * a);
            beta = 1.0 - alpha;
        }
        void set_p(type const p) {
            sp = p;
        }
        void set_curve(std::function<type(type, type)> curve) {
            this->curve = curve;
        }
        void set_enhance(type const e) {
            enhance = e;
        }
    };

    template<typename type, typename io_type>
    class mnamp
    {
    private:
        type sr;
        struct constants {
            static const uint32_t max_stages {32u};
            struct names {
                static const uint32_t out = 0u;
                static const uint32_t in = 1u;
                static const uint32_t cutoff = 2u;
                static const uint32_t stages = 3u;
                static const uint32_t resonance = 4u;
                static const uint32_t eps = 5u;
                static const uint32_t eq = 6u;
                static const uint32_t compensation = 7u;
                static const uint32_t volume = 8u;
                static const uint32_t gain = 9u;
                static const uint32_t curve = 10u;
                static const uint32_t threshold = 11u;
                static const uint32_t power = 12u;
            };
            static const uint32_t ports = 13u;
            enum struct conversion {none = 0u, linear = 1u, db = 2u};
        };
        io_type * ports[constants::ports];

        inline io_type * port(uint32_t name) const {
            return ports[name];
        }

        template <uint32_t name = constants::ports, typename return_type = type, const typename constants::conversion c = constants::conversion::linear>
        struct port_parameter {
            explicit port_parameter(mnamp const * m) : m{m} {
                input_filter.setparams(1000.0, 0.707, m->sr);
            }
            mnamp const * m;
            uint32_t const index = name;
            OnePole<type> input_filter;
            return_type operator()() {
                type in = *m->port(name);
                switch (c) {
                    case constants::conversion::db:
                        in = math::dbl(in);
                        input_filter.process(in);
                        in = input_filter.pass();
                        break;
                    case constants::conversion::linear:
                        input_filter.process(in);
                        in = input_filter.pass();
                        break;
                    default:
                        break;
                }
                return in;
            }
        };

        port_parameter<constants::names::cutoff> cutoff{this};
        port_parameter<constants::names::stages, uint32_t, constants::conversion::none> stages{this};
        port_parameter<constants::names::resonance> resonance{this};
        port_parameter<constants::names::eps> eps{this};
        port_parameter<constants::names::eq> eq{this};
        port_parameter<constants::names::compensation, type, constants::conversion::db> compensation{this};
        port_parameter<constants::names::volume, type, constants::conversion::db> volume{this};
        port_parameter<constants::names::gain, type, constants::conversion::db> gain{this};
        port_parameter<constants::names::curve, uint32_t, constants::conversion::none> curve_index{this};
        port_parameter<constants::names::threshold> threshold{this};
        port_parameter<constants::names::power, type, constants::conversion::linear> power{this};

        using Lowpass = OnePole<type>;
        using LowpassCascade = filter_cascade<type, Lowpass, 2u>;
        using Highpass = OnePoleHigh<OnePole<type>>;
        using HighpassCascade = filter_cascade<type, Highpass, 2u>;

        Lowpass lowpass;
        filter_cascade<type, Lowpass, 1u> splitter;
        filter_cascade<type, Lowpass, 1u> splitter_high;
        Highpass highpass;
        filter_parameters<type, Lowpass> lowpass_filter_parameters;
        filter_parameters<type, Highpass> highpass_filter_parameters;

        filter_cascade<type, Lowpass, 2u> adjust[constants::max_stages];
        Limit<type> main_limiter;
        std::array<Limit<type>, constants::max_stages> limiter;
        std::array<Stage<type>, constants::max_stages> stage;
        std::function<type(void)> const basic_threshold = []{return 1.0;};
        std::function<type(void)> const active_threshold = [this]{return this->threshold();};
        std::function<type(type, type)> const curve0 = curves::combine<type>(curves::f0<type>, curves::f1<type>, basic_threshold);
        std::function<type(type, type)> const curve1 = curves::combine<type>(curves::f2<type>, curves::f1<type>, basic_threshold);
        std::function<type(type, type)> const curve = curves::combine<type>(curve0, curve1, active_threshold);
        std::array<std::function<type(type, type)> const, 10u> selectable_curves
            {
                curve0,
                curve1,
                curve,
                curves::combine<type>(
                    curves::combine<type>(curves::f0<type>, curves::f2<type>, basic_threshold),
                    curves::combine<type>(curves::f1<type>, curves::f1<type>, basic_threshold),
                    active_threshold),
                curves::combine<type>(
                    curves::combine<type>(curves::f2<type>, curves::f0<type>, basic_threshold),
                    curves::combine<type>(curves::f0<type>, curves::f1<type>, basic_threshold),
                    active_threshold),
                curves::combine<type>(
                    curves::combine<type>(curves::f2<type>, curves::f1<type>, basic_threshold),
                    curves::combine<type>(curves::f0<type>, curves::f1<type>, basic_threshold),
                    active_threshold),
                curves::combine<type>(
                    curves::combine<type>(curves::f0<type>, curves::f0<type>, basic_threshold),
                    curves::combine<type>(curves::f0<type>, curves::f1<type>, basic_threshold),
                    active_threshold),
                curves::combine<type>(
                    curves::combine<type>(curves::f0<type>, curves::f0<type>, basic_threshold),
                    curves::combine<type>(curves::f0<type>, curves::f2<type>, basic_threshold),
                    active_threshold),
                curves::f1<type>,
                curves::f2<type>,
            };

    public:
        explicit mnamp(type rate) : sr(rate) {
            lowpass_filter_parameters.append(lowpass);
            highpass_filter_parameters.append(highpass);
        }
        ~mnamp() {}
    private:
    public:
        void connect_port(const uint32_t port, void *data) {
            if (port < constants::ports)
                ports[port] = (io_type *) data;
        }
        void activate() {
            highpass_filter_parameters.setparams(25.0, 0.707, sr);
            lowpass_filter_parameters.setparams(22000.0, 0.707, sr);
        }
        void inline run(const uint32_t n) {
            for (uint32_t i = 0; i < constants::ports; ++i)
                if (!ports[i]) return;

            // Ports
            io_type * const out = ports[constants::names::out];
            const io_type * const x = ports[constants::names::in];
            const type cutoff = this->cutoff();
            const type resonance = this->resonance();
            const type eps = this->eps();
            uint32_t const stages = this->stages();
            const type mix = std::sqrt(this->eq());
            const type compensation = this->compensation();
            const type volume = this->volume();
            const type gain = this->gain();
            const type threshold = this->threshold();
            const type power = this->power();

            // Preprocessing
            lowpass.setparams(0.125, 0.707, 1.0);
            splitter.setparams(cutoff / sr, 1.0  * 1000.0 / (1.0 + cutoff), 1.0);
            splitter_high.setparams((7500.0 - cutoff) / sr, 1.0 * 1000.0 / (1.0 + cutoff), 1.0);

            // Processing loop.
            for (uint32_t i = 0; i < n; ++i) {
                type t = x[i];

                lowpass.process(t);
                t = lowpass.pass();
                highpass.process(t);
                t = highpass.pass();

                splitter.process(t);
                splitter_high.process(t);
                type bass = splitter.pass();
                type high = t - splitter_high.pass();
                type mid = t - bass - high;
                t = (high - bass) * mix + bass + resonance * mid;
                t = t / (1. + resonance);

                for (uint32_t h = 0; h < stages; ++h) {
                    stage[h].set_enhance(1.27 + eps);
                    stage[h].set_p(power);
                    stage[h].set_gain(gain);
                    stage[h].set_curve(selectable_curves[curve_index()]);
                    stage[h].set_alphabeta((0.250 * threshold * soft(t)) + 0.250);
                    t = stage[h].process(t);
                    t = t * compensation;
                }
                t = t * volume;
                out[i] = t;
            }
        }
    };

    template <typename type, typename io_type>
    LV2_Handle instantiate (
        const struct LV2_Descriptor *descriptor,
        const double rate,
        const char *bundle_path,
        const LV2_Feature *const *features) 
    {
        mnamp<type, io_type> *a = new mnamp<type, io_type>{type(rate)};
        return a;
    }

    template <typename type, typename io_type>
    void connect_port (LV2_Handle instance, const uint32_t port, void *data)
    {
        mnamp<type, io_type> *a = (mnamp<type, io_type> *) instance;
        if (!a) return;
        a->connect_port(port, data);
    }

    template <typename type, typename io_type>
    void activate (LV2_Handle instance)
    {
        mnamp<type, io_type> *a = (mnamp<type, io_type> *) instance;
        if (!a) return;
        a->activate();
    }

    template <typename type, typename io_type>
    void inline run (LV2_Handle instance, const uint32_t n)
    {
        mnamp<type, io_type> *amp = (mnamp<type, io_type> *) instance;
        if (!amp) return;
        amp->run(n);
    }
    void deactivate (LV2_Handle instance)
    {}
    template <typename type, typename io_type>
    void cleanup (LV2_Handle instance)
    {
        mnamp<type, io_type> *a = (mnamp<type, io_type> *) instance;
        if (!a) return;
        delete a;
    }
    const void *extension_data (const char *uri)
    {
        return nullptr;
    }
}

// Plugin linkage.

#ifdef USE_DOUBLE
using processing_type = double;
using io_type = float;
#else
using processing_type = float;
using io_type = float;
#endif

static LV2_Descriptor const descriptor =
{
    .URI = "urn:omnp:mnamp",
    .instantiate = mnamp::instantiate<processing_type, io_type>,
    .connect_port = mnamp::connect_port<processing_type, io_type>,
    .activate = mnamp::activate<processing_type, io_type>,
    .run = mnamp::run<processing_type, io_type>,
    .deactivate = mnamp::deactivate,
    .cleanup = mnamp::cleanup<processing_type, io_type>,
    .extension_data = mnamp::extension_data,
};

LV2_SYMBOL_EXPORT const LV2_Descriptor *lv2_descriptor (const uint32_t index)
{
    if (index == 0) return &descriptor;
    return nullptr;
}
