#include "../microfacet.h"

Spectrum eval_op::operator()(const DisneyDiffuse &bsdf) const {
    if (dot(vertex.geometric_normal, dir_in) < 0 ||
            dot(vertex.geometric_normal, dir_out) < 0) {
        // No light below the surface
        return make_zero_spectrum();
    }
    // Flip the shading frame if it is inconsistent with the geometry normal
    Frame frame = vertex.shading_frame;
    if (dot(frame.n, dir_in) < 0) {
        frame = -frame;
    }

    Real cos_i = abs(dot(frame.n, dir_in));
    Real cos_o = fmax(abs(dot(frame.n, dir_out)), Real(0));
    if (cos_i <= 0 || cos_o <= 0) {
        return make_zero_spectrum();
    }

    //textures
    Spectrum base_color =
        eval(bsdf.base_color, vertex.uv, vertex.uv_screen_size, texture_pool);

    Real roughness =
        eval(bsdf.roughness, vertex.uv, vertex.uv_screen_size, texture_pool);

    Real subsurface =
        eval(bsdf.subsurface, vertex.uv, vertex.uv_screen_size, texture_pool);

    roughness = std::clamp(roughness, Real(0), Real(1));
    subsurface = std::clamp(subsurface, Real(0), Real(1));  

    //half vector
    Vector3 h_unnorm = dir_in + dir_out;
    Real h_len2 = dot(h_unnorm, h_unnorm);
    if (h_len2 <= 0) {
        return make_zero_spectrum();
    }
    
    Vector3 half_vector = h_unnorm / sqrt(h_len2);

    Real hdotwo2 = pow(abs(dot(half_vector, dir_out)), 2);

    
    Real F_D90 = 0.5 + 2 * roughness * hdotwo2;

    Real ndotwi = abs(dot(frame.n, dir_in));
    Real FD_wi = 1 + (F_D90 - 1) * pow(1 - ndotwi, 5);

    Real ndotwo = abs(dot(frame.n, dir_out));
    Real FD_wo = 1 + (F_D90 - 1) * pow(1 - ndotwo, 5);

    //base diffuse
    Spectrum f_baseDiffuse = (base_color / c_PI) * FD_wi * FD_wo * cos_o;

    //subsurface
    Real FSS90 = roughness * hdotwo2;
    Real FSS_wi = 1 + (FSS90 - 1) * pow(1 - ndotwi, 5);
    Real FSS_wo = 1 + (FSS90 - 1) * pow(1 - ndotwo, 5);

    Real demon = cos_i + ndotwo;

    if(demon <= 0) {
        return make_zero_spectrum();
    }

    Real ss_mix = (FSS_wi * FSS_wo) * (1 / demon - 0.5) + 0.5;

    Spectrum f_subsurface = (1.25 * base_color / c_PI) * ss_mix * cos_o;

    return (1 - subsurface) * f_baseDiffuse + subsurface * f_subsurface;

    // //transform directions to local space
    // Vector3 local_dir_in = to_local(frame, dir_in);
    // Vector3 local_dir_out = to_local(frame, dir_out);

    // //Get texture values
    // Spectrum base_color = bsdf.base_color.eval(
    //     vertex.uv, vertex.uv_screen_size, texture_pool);
    // Real roughness = bsdf.roughness.eval(
    //     vertex.uv, vertex.uv_screen_size, texture_pool);
    // Real subsurface = bsdf.subsurface.eval(
    //     vertex.uv, vertex.uv_screen_size, texture_pool);
    
    // //Compute half vector(For Fresnel terms)
    // Vector3 half_vector = normalize(local_dir_in + local_dir_out);

    // //Compute dot products
    // Real n_dot_in = local_dir_in.z;
    // Real n_dot_out = local_dir_out.z;
    // Real h_dot_out = dot(half_vector, local_dir_out);
    // h_dot_out = std::clamp(h_dot_out, Real(0), Real(1));

    // //Base Diffuse
    // //F_D(w) = (1+(F_D90-1)(1-|n.w|)^5)
    // Real F_D90 = 0.5 + 2 * roughness * h_dot_out * h_dot_out;
    // Real F_D = 1 + (F_D90 - 1) * pow(1 - n_dot_out, 5);
    // Real F_D_out = 1 + (F_D90 - 1) * pow(1 - n_dot_in, 5);

    // //f_baseDiffuse = (baseColor / pi) * F_D(w_in) * F_D(w_out) * cos(theta_out)
    // Spectrum f_baseDiffuse = (base_color / c_PI) * F_D_in * F_D_out * n_dot_out;

    


    // Homework 1: implement this!
    //return make_zero_spectrum();
}

Real pdf_sample_bsdf_op::operator()(const DisneyDiffuse &bsdf) const {
    if (dot(vertex.geometric_normal, dir_in) < 0 ||
            dot(vertex.geometric_normal, dir_out) < 0) {
        // No light below the surface
        return 0;
    }
    // Flip the shading frame if it is inconsistent with the geometry normal
    Frame frame = vertex.shading_frame;
    if (dot(frame.n, dir_in) < 0) {
        frame = -frame;
    }
    
    // Homework 1: implement this!
    return fmax(dot(frame.n, dir_out), 0)/c_PI;
}

std::optional<BSDFSampleRecord> sample_bsdf_op::operator()(const DisneyDiffuse &bsdf) const {
    if (dot(vertex.geometric_normal, dir_in) < 0) {
        // No light below the surface
        return {};
    }
    // Flip the shading frame if it is inconsistent with the geometry normal
    Frame frame = vertex.shading_frame;
    if (dot(frame.n, dir_in) < 0) {
        frame = -frame;
    }
    

    //cosine-weighted hemisphere sampling
    Vector3 local_wo = sample_cos_hemisphere(rnd_param_uv);

    Vector3 dir_out = to_world(frame, local_wo);

    if (dot(vertex.geometric_normal, dir_out) < 0) {
        return {};
    }

    Real roughness = eval(bsdf.roughness,
                         vertex.uv,
                         vertex.uv_screen_size,
                         texture_pool);
    roughness = std::clamp(roughness, Real(0), Real(1));

    return BSDFSampleRecord{
        dir_out,
        0, // no refraction
        roughness
    };
    // Homework 1: implement this!
    //return {};
}

TextureSpectrum get_texture_op::operator()(const DisneyDiffuse &bsdf) const {
    return bsdf.base_color;
}
