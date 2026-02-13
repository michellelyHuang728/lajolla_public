#pragma once

// The simplest volumetric renderer: 
// single absorption only homogeneous volume
// only handle directly visible light sources
Spectrum vol_path_tracing_1(const Scene &scene,
                            int x, int y, /* pixel coordinates */
                            pcg32_state &rng) {
    // Homework 2: implememt this!
    //Generate primary ray
    int w = scene.camera.width;
    int h = scene.camera.height;

    Vector2 screen_pos((x+next_pcg32_real<Real>(rng)) / w, (y+next_pcg32_real<Real>(rng)) / h);
    
    Ray ray = sample_primary(scene.camera, screen_pos);

    RayDifferential ray_diff = RayDifferential{Real(0), Real(0)};

    std::optional<PathVertex> isect = intersect(scene, ray, ray_diff);

    if(!isect) return make_zero_spectrum();

    PathVertex vertex = *isect;

    if(!is_light(scene.shapes[vertex.shape_id])){
        return make_zero_spectrum();
    }

    Spectrum Le = emission(vertex, -ray.dir, scene);
    //int mid = scene.camera.medium_id;
    int mid = scene.camera.medium_id;
    if (mid < 0) mid = vertex.exterior_medium_id;
    if (mid < 0) return Le;

    if(mid<0){
        return Le;
    }

    const Medium &m = scene.media[mid];

    Spectrum sigma_a = get_sigma_a(m, ray.org);

    Real t_hit= distance(vertex.position, ray.org);

    Spectrum T = exp(-sigma_a * t_hit);

    //return T * Le;
    return T * Le;
}

// The second simplest volumetric renderer: 
// single monochromatic homogeneous volume with single scattering,
// no need to handle surface lighting, only directly visible light source
Spectrum vol_path_tracing_2(const Scene &scene,
                            int x, int y, /* pixel coordinates */
                            pcg32_state &rng) {
    // Homework 2: implememt this!
    int w = scene.camera.width;
    int h = scene.camera.height;

    Vector2 screen_pos((x+next_pcg32_real<Real>(rng)) / w, (y+next_pcg32_real<Real>(rng)) / h);

    Ray camera_ray = sample_primary(scene.camera, screen_pos);

    RayDifferential ray_diff = RayDifferential{Real(0), Real(0)};

    std::optional<PathVertex> isect_opt = intersect(scene, camera_ray, ray_diff);
    bool hit_surface = (bool)isect_opt;
    PathVertex isect;
    Real t_hit = infinity<Real>();
    if (hit_surface) {
        isect = *isect_opt;
        t_hit = distance(isect.position, camera_ray.org);
    }


    int mid = scene.camera.medium_id;
    if (mid < 0 && hit_surface) mid = isect.exterior_medium_id;
    if(mid<0){
        if(hit_surface && is_light(scene.shapes[isect.shape_id])){
            return emission(isect, -camera_ray.dir, scene);
        }
        return make_zero_spectrum();
    }

    const Medium &m = scene.media[mid];

    Spectrum sigma_a = get_sigma_a(m, camera_ray.org);
    Spectrum sigma_s = get_sigma_s(m, camera_ray.org);
    Spectrum sigma_t = sigma_a + sigma_s;

    Real sigma_t_scalar = max(sigma_t);
    if(sigma_t_scalar <= 0){
        if(hit_surface && is_light(scene.shapes[isect.shape_id])){
            return emission(isect, -camera_ray.dir, scene);
        }
        return make_zero_spectrum();
    }

    //Real t_hit = distance(isect.position, camera_ray.org);

    Real u = next_pcg32_real<Real>(rng);

    u = min(max(u, Real(1e-6)), Real(1) - 1e-7);

    Real t = -log(Real(1) - u) / sigma_t_scalar;

    if (t < t_hit){
        Vector3 scatter_pos = camera_ray.org + camera_ray.dir * t;

        Spectrum transmittance = exp(-sigma_t * t);
        Real trans_pdf = sigma_t_scalar * exp(-sigma_t_scalar * t);

        Vector2 light_uv(next_pcg32_real<Real>(rng), next_pcg32_real<Real>(rng));
        Real light_w = next_pcg32_real<Real>(rng);
        Real shape_w = next_pcg32_real<Real>(rng);


        int light_id = sample_light(scene, light_w);
        const Light &light = scene.lights[light_id];

        PointAndNormal point_on_light =
            sample_point_on_light(light, scatter_pos, light_uv, shape_w, scene);

        Vector3 wi = normalize(point_on_light.position - scatter_pos);
        Real dist2 = distance_squared(point_on_light.position, scatter_pos);
        Real dist = sqrt(dist2);

        Ray shadow_ray{scatter_pos, wi,
                       get_shadow_epsilon(scene),
                       (Real(1) - get_shadow_epsilon(scene)) * dist};
        if (occluded(scene, shadow_ray)) {
            return make_zero_spectrum();
        }

        Real cos_light = max(-dot(wi, point_on_light.normal), Real(0));
        if (cos_light <= 0) return make_zero_spectrum();
        Real G = cos_light / dist2;


        Vector3 wo = -camera_ray.dir;
        PhaseFunction phase = get_phase_function(m);
        Spectrum rho = eval(phase, wo, wi);


        Spectrum Le = emission(light, -wi, Real(0), point_on_light, scene);

        Spectrum Tr_light = exp(-sigma_t * dist);

        Real p_light = light_pmf(scene, light_id) *
                       pdf_point_on_light(light, point_on_light, scatter_pos, scene);
        if (p_light <= 0) return make_zero_spectrum();

        Spectrum L_s1 = (rho * G) * (Tr_light * Le);

        // return (transmittance / trans_pdf) * sigma_s * (L_s1 / p_light);
        // Spectrum weight = sigma_s / Spectrum{sigma_t_scalar};
        // return weight * (L_s1 / p_light);

        return (transmittance / trans_pdf) * sigma_s * (L_s1 / p_light);



    }
    Spectrum transmittance = exp(-sigma_t * t_hit);
    Real trans_pdf = exp(-sigma_t_scalar * t_hit);

    if (!is_light(scene.shapes[isect.shape_id])) return make_zero_spectrum();
    Spectrum Le = emission(isect, -camera_ray.dir, scene);

    // transmittance / trans_pdf cancels to ~1 (monochromatic), but keep for consistency
    return (transmittance / trans_pdf) * Le;

    //return make_zero_spectrum();
}

// The third volumetric ren-=derer (not so simple anymore): 
// multiple monochromatic homogeneous volumes with multiple scattering
// no need to handle surface lighting, only directly visible light source
Spectrum vol_path_tracing_3(const Scene &scene,
                            int x, int y, /* pixel coordinates */
                            pcg32_state &rng) {
    // Homework 2: implememt this!
    int w = scene.camera.width;
    int h = scene.camera.height;

    Vector2 screen_pos((x+next_pcg32_real<Real>(rng)) / w, (y+next_pcg32_real<Real>(rng)) / h);

    Ray ray = sample_primary(scene.camera, screen_pos);
    int current_medium = scene.camera.medium_id;
    
    Spectrum throughput = Spectrum{Real(1), Real(1), Real(1)};
    Spectrum radiance   = make_zero_spectrum();

    int bounces = 0;

    while (true){
        RayDifferential ray_diff = RayDifferential{Real(0), Real(0)};
        std::optional<PathVertex> isect_opt = intersect(scene, ray, ray_diff);
        bool hit_surface = (bool)isect_opt;

        PathVertex isect;
        Real t_hit = infinity<Real>();
        if (hit_surface) {
            isect = *isect_opt;
            t_hit = distance(isect.position, ray.org);
        }

        bool scatter = false;

        Spectrum transmittance = Spectrum{Real(1), Real(1), Real(1)};
        Real trans_pdf = Real(1);
        Real t_segment = t_hit;

        if (current_medium >= 0) {
            const Medium &m = scene.media[current_medium];

            Spectrum sigma_a = get_sigma_a(m, ray.org);
            Spectrum sigma_s = get_sigma_s(m, ray.org);
            Spectrum sigma_t = sigma_a + sigma_s;

            Real sigma_t_scalar = max(sigma_t);

            if (sigma_t_scalar > 0) {
                Real u = next_pcg32_real<Real>(rng);
                u = min(max(u, Real(1e-6)), Real(1) - Real(1e-7));
                Real t = -log(Real(1) - u) / sigma_t_scalar;

                if (t < t_hit) {
                    // scatter in medium
                    scatter = true;
                    t_segment = t;

                    transmittance = exp(-sigma_t * t_segment);
                    trans_pdf     = sigma_t_scalar * exp(-sigma_t_scalar * t_segment);
                } else {
                    scatter = false;
                    t_segment = t_hit;

                    transmittance = exp(-sigma_t * t_segment);
                    trans_pdf     = exp(-sigma_t_scalar * t_segment);
                }

                ray.org = ray.org + ray.dir * t_segment;

                throughput *= (transmittance / trans_pdf);
            }else{
                scatter = false;
                t_segment = t_hit;

                ray.org = ray.org + ray.dir * t_segment;
            }
    }else{
        scatter = false;
        t_segment = t_hit;
        if (hit_surface) {
            ray.org = ray.org + ray.dir * t_segment;
        } else {
            // no medium + no surface => nothing to accumulate
            break;
        }
    }

    if(!scatter){
        if (!hit_surface) {
            break;
        }

        if (is_light(scene.shapes[isect.shape_id])) {
            radiance += throughput * emission(isect, -ray.dir, scene);
        }

            
        if (scene.options.max_depth != -1 && bounces >= scene.options.max_depth - 1) {
            break;
        }

        if (isect.material_id == -1) {

            // if (!never_scattered) {
            //     multi_trans_pdf *= trans_pdf;
            // }

            // current_medium = update_medium_id(isect, ray, current_medium);

            if (isect.interior_medium_id != isect.exterior_medium_id) {
                if (dot(ray.dir, isect.geometric_normal) > 0) {
                    current_medium = isect.exterior_medium_id;
                } else {
                    current_medium = isect.interior_medium_id;
                }
            }

            Real eps = get_shadow_epsilon(scene);
            ray.org = isect.position + ray.dir * eps;

            bounces += 1;

            if (bounces >= scene.options.rr_depth) {
                Real rr_prob = min(max(throughput), Real(0.95));
                if (next_pcg32_real<Real>(rng) > rr_prob) break;
                throughput /= rr_prob;
            }

            continue;
        }
        break;
    }
    //return make_zero_spectrum();
    {
        const Medium &m = scene.media[current_medium];
        Spectrum sigma_s = get_sigma_s(m, ray.org);

        PhaseFunction phase = get_phase_function(m);

        //Vector3 wo = -ray.dir;
        // Vector3 wi = sample_phase_function(phase, wo, rng);

        // Real phase_pdf = pdf_sample_phase_function(phase, wo, wi);
        //PhaseFunction phase = get_phase_function(m);
        Vector3 wo = -ray.dir;

        Vector2 rnd(next_pcg32_real<Real>(rng), next_pcg32_real<Real>(rng));
        std::optional<Vector3> wi_opt = sample_phase_function(phase, wo, rnd);
        if (!wi_opt) break;
        Vector3 wi = *wi_opt;
        Real phase_pdf = pdf_sample_phase(phase, wo, wi);
        if (phase_pdf <= 0) break;

        Spectrum phase_val = eval(phase, wo, wi);

        throughput *= (sigma_s * phase_val / phase_pdf);

        ray.dir = wi;

        Real eps = get_shadow_epsilon(scene);
        ray.org = ray.org + ray.dir * eps;
    }
        if (scene.options.max_depth != -1 && bounces >= scene.options.max_depth - 1) {
            break;
        }

        bounces += 1;
        if(bounces >= scene.options.rr_depth){
            Real rr_prob = min(max(throughput), Real(0.95));
            if (next_pcg32_real<Real>(rng) > rr_prob) break;
            throughput /= rr_prob;
        }

    }
    return radiance;
}

// helper: update medium when passing an index-matching surface
static inline int update_medium_id(const PathVertex &isect, const Ray &ray, int cur_mid) {
    if (isect.interior_medium_id == isect.exterior_medium_id) return cur_mid;
    // ray.dir points forward; use geometric normal to decide inside/outside
    if (dot(ray.dir, isect.geometric_normal) > 0) {
        return isect.exterior_medium_id;
    } else {
        return isect.interior_medium_id;
    }
}

// helper: trace a shadow ray to a target point, skipping index-matching surfaces,
// accumulating transmittance T and the "no-scatter" pdf (product of exp(-sigma_t_scalar * d))
static inline bool transmittance_to_point(
    const Scene &scene,
    const Vector3 &p0,
    const Vector3 &p1,
    int start_medium,
    int main_bounces,                 // current bounces in main path (for max_depth check)
    Spectrum &T_out,
    Real &p_trans_out) {

    Vector3 dir = normalize(p1 - p0);
    Real total_dist = distance(p1, p0);

    Ray shadow_ray{p0, dir, get_shadow_epsilon(scene),
                   (Real(1) - get_shadow_epsilon(scene)) * total_dist};

    Spectrum T = Spectrum{Real(1), Real(1), Real(1)};
    Real p_trans = Real(1);

    int mid = start_medium;
    int shadow_bounces = 0;

    Vector3 cur_p = p0;

    while (true) {
        // intersect along the remaining segment
        RayDifferential rd{Real(0), Real(0)};
        std::optional<PathVertex> hit_opt = intersect(scene, shadow_ray, rd);

        Real next_t = total_dist; // distance to target if nothing blocks
        bool hit = (bool)hit_opt;

        PathVertex hitv;
        if (hit) {
            hitv = *hit_opt;
            next_t = distance(hitv.position, cur_p);
            // clamp: if intersection is beyond target, treat as no hit
            if (next_t >= total_dist) {
                hit = false;
                next_t = total_dist;
            }
        }

        // accumulate transmittance in current medium for this segment
        if (mid >= 0) {
            const Medium &m = scene.media[mid];
            Spectrum sigma_a = get_sigma_a(m, cur_p);
            Spectrum sigma_s = get_sigma_s(m, cur_p);
            Spectrum sigma_t = sigma_a + sigma_s;

            Real sigma_t_scalar = max(sigma_t);
            T *= exp(-sigma_t * next_t);
            p_trans *= exp(-sigma_t_scalar * next_t);
        }

        // reached target with no blocking
        if (!hit) {
            T_out = T;
            p_trans_out = p_trans;
            return true;
        }

        // hit something before reaching target
        if (hitv.material_id >= 0) {
            // opaque surface blocks
            T_out = make_zero_spectrum();
            p_trans_out = Real(0);
            return false;
        }

        // index-matching surface: pass through (counts as one connection vertex)
        shadow_bounces += 1;
        if (scene.options.max_depth != -1 &&
            (main_bounces + shadow_bounces + 1) >= scene.options.max_depth) {
            T_out = make_zero_spectrum();
            p_trans_out = Real(0);
            return false;
        }

        // update medium if transition
        mid = update_medium_id(hitv, shadow_ray, mid);

        // advance point and continue
        Real eps = get_shadow_epsilon(scene);
        cur_p = hitv.position + dir * eps;

        total_dist = distance(p1, cur_p);
        shadow_ray.org = cur_p;
        shadow_ray.tnear = eps;
        shadow_ray.tfar = (Real(1) - eps) * total_dist;
    }
}

// helper: volumetric next event estimation at a scattering point p
static inline Spectrum nee_at_scatter(
    const Scene &scene,
    const Vector3 &p,
    const Vector3 &dir_view,      // direction from p toward camera (wo)
    int current_medium,
    int bounces,
    pcg32_state &rng,
    Real &pdf_nee_out,            // area-measure pdf of sampling this light point
    Real &pdf_phase_area_out) {   // "phase path" pdf in area measure (for MIS)

    // 1) sample a light and a point on it
    Vector2 light_uv(next_pcg32_real<Real>(rng), next_pcg32_real<Real>(rng));
    Real light_w = next_pcg32_real<Real>(rng);
    Real shape_w = next_pcg32_real<Real>(rng);

    int light_id = sample_light(scene, light_w);
    const Light &light = scene.lights[light_id];

    PointAndNormal pl =
        sample_point_on_light(light, p, light_uv, shape_w, scene);

    Vector3 dir_light = normalize(pl.position - p);
    Real dist2 = distance_squared(pl.position, p);
    Real dist = sqrt(dist2);

    // geometry term
    Real cos_light = max(-dot(dir_light, pl.normal), Real(0));
    if (cos_light <= 0) {
        pdf_nee_out = 0;
        pdf_phase_area_out = 0;
        return make_zero_spectrum();
    }
    Real G = cos_light / dist2;

    // 2) transmittance (and its "no-scatter" pdf product) along shadow ray, skipping index-matching
    Spectrum T_light;
    Real p_trans;
    bool ok = transmittance_to_point(scene, p, pl.position, current_medium, bounces, T_light, p_trans);
    if (!ok) {
        pdf_nee_out = 0;
        pdf_phase_area_out = 0;
        return make_zero_spectrum();
    }

    // 3) phase function
    PhaseFunction phase = get_phase_function(scene.media[current_medium]);
    Spectrum rho = eval(phase, dir_view, dir_light);

    // 4) emitted radiance
    Spectrum Le = emission(light, -dir_light, Real(0), pl, scene);

    // 5) pdf_nee (area measure)
    Real p_nee = light_pmf(scene, light_id) *
                 pdf_point_on_light(light, pl, p, scene);
    if (p_nee <= 0) {
        pdf_nee_out = 0;
        pdf_phase_area_out = 0;
        return make_zero_spectrum();
    }

    // 6) phase-alternative pdf in area measure (solid-angle -> area) + survival pdf along the way
    Real p_phase = pdf_sample_phase(phase, dir_view, dir_light); // solid angle
    Real p_phase_area = p_phase * G * p_trans;

    pdf_nee_out = p_nee;
    pdf_phase_area_out = p_phase_area;

    // contribution without MIS weight (caller applies MIS)
    return (T_light * G) * (rho * Le) / p_nee;
}

static inline int find_diffuse_area_light_id_by_shape(const Scene &scene, int shape_id) {
    for (int i = 0; i < (int)scene.lights.size(); i++) {
        if (auto *al = std::get_if<DiffuseAreaLight>(&scene.lights[i])) {
            if (al->shape_id == shape_id) return i;
        }
    }
    return -1;
}



// The fourth volumetric renderer: 
// multiple monochromatic homogeneous volumes with multiple scattering
// with MIS between next event estimation and phase function sampling
// still no surface lighting
Spectrum vol_path_tracing_4(const Scene &scene,
                            int x, int y, /* pixel coordinates */
                            pcg32_state &rng) {
    // Homework 2: implememt this!
    int w = scene.camera.width;
    int h = scene.camera.height;

    Vector2 screen_pos((x+next_pcg32_real<Real>(rng)) / w, (y+next_pcg32_real<Real>(rng)) / h);

    Ray ray = sample_primary(scene.camera, screen_pos);

    int current_medium = scene.camera.medium_id;

    Spectrum throughput = Spectrum{Real(1), Real(1), Real(1)};
    Spectrum radiance   = make_zero_spectrum();

    int bounces = 0;

    bool never_scattered = true;
    Real dir_pdf_cache = 0;
    Real multi_trans_pdf = 1;
    Vector3 nee_p_cache = ray.org;

    while (true){
        RayDifferential ray_diff{Real(0), Real(0)};
        std::optional<PathVertex> isect_opt = intersect(scene, ray, ray_diff);
        bool hit_surface = (bool)isect_opt;

        PathVertex isect;
        Real t_hit = infinity<Real>();
        if (hit_surface) {
            isect = *isect_opt;
            t_hit = distance(isect.position, ray.org);
        }

        bool scatter = false;
        Real t_segment = t_hit;

        Spectrum transmittance = Spectrum{Real(1), Real(1), Real(1)};
        Real trans_pdf = Real(1);

        if (current_medium >= 0) {
            const Medium &m = scene.media[current_medium];
            Spectrum sigma_a = get_sigma_a(m, ray.org);
            Spectrum sigma_s = get_sigma_s(m, ray.org);
            Spectrum sigma_t = sigma_a + sigma_s;

            Real sigma_t_scalar = max(sigma_t);

            if (sigma_t_scalar > 0) {
                Real u = next_pcg32_real<Real>(rng);
                u = min(max(u, Real(1e-6)), Real(1) - Real(1e-7));
                Real t = -log(Real(1) - u) / sigma_t_scalar;

                if (t < t_hit) {
                    scatter = true;
                    t_segment = t;
                    transmittance = exp(-sigma_t * t_segment);
                    trans_pdf     = sigma_t_scalar * exp(-sigma_t_scalar * t_segment);
                    never_scattered = false;
                } else {
                    scatter = false;
                    t_segment = t_hit;
                    transmittance = exp(-sigma_t * t_segment);
                    trans_pdf     = exp(-sigma_t_scalar * t_segment);
                }

                ray.org = ray.org + ray.dir * t_segment;

                throughput *= (transmittance/trans_pdf);

                // if (!never_scattered && !scatter){
                //     multi_trans_pdf *= trans_pdf;
                // }
                // never_scattered = false;    
            } else {
                scatter = false;
                if(!hit_surface) break;
                ray.org = ray.org + ray.dir * t_segment;
                trans_pdf = Real(1);
            }
        } else {
            scatter = false;
            if (!hit_surface) break;
            ray.org = ray.org + ray.dir * t_segment;
            trans_pdf = Real(1);
        }

        if(!scatter){
            if (!hit_surface) {
                break;
            }

            if (is_light(scene.shapes[isect.shape_id])) {
                Spectrum Le = emission(isect, -ray.dir, scene);
                //radiance += throughput * Le;

                if(never_scattered){
                     radiance += throughput * Le;
                 }else{
                    //int light_id = scene.shapes[isect.shape_id].light_id;
                    int light_id = find_diffuse_area_light_id_by_shape(scene, isect.shape_id);
                    
                    const Light &light = scene.lights[light_id];

                    PointAndNormal pl;
                    pl.position = isect.position;
                    pl.normal   = isect.geometric_normal;

                    Real pdf_nee = light_pmf(scene, light_id) *
                                pdf_point_on_light(light, pl, nee_p_cache, scene);

                    
                    Vector3 dir_light = normalize(pl.position - nee_p_cache);
                    Real dist2 = distance_squared(pl.position, nee_p_cache);
                    Real cos_light = max(-dot(dir_light, pl.normal), Real(0));
                    Real G = (cos_light > 0) ? (cos_light / dist2) : Real(0);

                    Real pdf_phase_area = dir_pdf_cache * G * multi_trans_pdf;

                    // 3) power heuristic
                    Real w = Real(1);
                    if (pdf_nee > 0 || pdf_phase_area > 0) {
                        Real a = pdf_phase_area * pdf_phase_area;
                        Real b = pdf_nee * pdf_nee;
                        w = a / (a + b);
                    }

                    radiance += throughput * Le * w;
                    

                    // const Light &light = scene.lights[light_id];
                    // PointAndNormal pl;
                    // pl.position = isect.position;
                    // pl.normal = isect.geometric_normal;
                    
                    // Real pdf_nee = light_pmf(scene, light_id) *
                    //                pdf_point_on_light(light, pl, nee_p_cache, scene);
                    // Vector3 dir_light = normalize(pl.position - nee_p_cache);
                    // Real dist2 = distance_squared(pl.position, nee_p_cache);
                    // Real cos_light = max(-dot(dir_light, pl.normal), Real(0));
                    // Real G = (cos_light > 0) ? (cos_light / dist2) : 0;

                    // Real pdf_phase_area = dir_pdf_cache * G * multi_trans_pdf;

                    // Real w = 1;
                    // if (pdf_nee > 0 || pdf_phase_area > 0) {
                    //     Real a = pdf_phase_area * pdf_phase_area;
                    //     Real b = pdf_nee * pdf_nee;
                    //     w = a / (a + b);
                    // }
                    // radiance += throughput * Le * w;
                //     radiance += throughput * Le;

                }
            }

            
            if (scene.options.max_depth != -1 && bounces >= scene.options.max_depth - 1) {
                break;
            }

            if (isect.material_id == -1) {
                if (!never_scattered) {
                    multi_trans_pdf *= trans_pdf;
                }
                current_medium = update_medium_id(isect, ray, current_medium);

                Real eps = get_shadow_epsilon(scene);
                ray.org = isect.position + ray.dir * eps;

                bounces += 1;

                if (bounces >= scene.options.rr_depth) {
                    Real rr_prob = min(max(throughput), Real(0.95));
                    if (next_pcg32_real<Real>(rng) > rr_prob) break;
                    throughput /= rr_prob;
                }

                continue;
            }
            break;
        }

        {
            const Medium &m = scene.media[current_medium];
            Spectrum sigma_s = get_sigma_s(m, ray.org);

            Vector3 wo = -ray.dir;

            Real pdf_nee = 0, pdf_phase_area = 0;
            Spectrum nee_contrib = nee_at_scatter(scene, ray.org, wo, current_medium, bounces, rng, pdf_nee, pdf_phase_area);

            Real w_nee = 1;
            if (pdf_nee > 0 || pdf_phase_area > 0) {
                Real a = pdf_nee * pdf_nee;
                Real b = pdf_phase_area * pdf_phase_area;
                w_nee = a / (a + b);
            }

            radiance += throughput * sigma_s * nee_contrib * w_nee;

            PhaseFunction phase = get_phase_function(m);
            Vector2 rnd(next_pcg32_real<Real>(rng), next_pcg32_real<Real>(rng));
            std::optional<Vector3> wi_opt = sample_phase_function(phase, wo, rnd);
            if (!wi_opt) break;

            Vector3 wi = *wi_opt;
            Real dir_pdf = pdf_sample_phase(phase, wo, wi);
            if (dir_pdf <= 0) break;

            Spectrum phase_val = eval(phase, wo, wi);

            throughput *= (sigma_s * phase_val / dir_pdf);

            //never_scattered = false;
            dir_pdf_cache = dir_pdf;
            multi_trans_pdf = 1;
            nee_p_cache = ray.org;

            ray.dir = wi;
            Real eps = get_shadow_epsilon(scene);
            ray.org = ray.org + ray.dir * eps;
        }
        if (scene.options.max_depth != -1 && bounces >= scene.options.max_depth - 1) {
            break;
        }

        bounces += 1;
        if(bounces >= scene.options.rr_depth){
            Real rr_prob = min(max(throughput), Real(0.95));
            if (next_pcg32_real<Real>(rng) > rr_prob) break;
            throughput /= rr_prob;
        }
    }
    return radiance;

    //return make_zero_spectrum();
}

// The fifth volumetric renderer: 
// multiple monochromatic homogeneous volumes with multiple scattering
// with MIS between next event estimation and phase function sampling
// with surface lighting
Spectrum vol_path_tracing_5(const Scene &scene,
                            int x, int y, /* pixel coordinates */
                            pcg32_state &rng) {
    // Homework 2: implememt this!
    return make_zero_spectrum();
}

// The final volumetric renderer: 
// multiple chromatic heterogeneous volumes with multiple scattering
// with MIS between next event estimation and phase function sampling
// with surface lighting
Spectrum vol_path_tracing(const Scene &scene,
                          int x, int y, /* pixel coordinates */
                          pcg32_state &rng) {
    // Homework 2: implememt this!
    return make_zero_spectrum();
}
