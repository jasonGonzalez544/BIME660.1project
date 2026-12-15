
rng(7);  % makes the quantum-noise realization reproducible

dists = [0.7,1.0,1.2,1.5,2.0];
figure
hold on
for i = 1:length(dists)
    cfg = ct_default_config();
    %TO CHANGE
    cfg.focalSpot.FWHM_mm = dists(i);

    phantom = ct_make_phantom(cfg);

    materials = ct_material_attenuation(cfg.physics.energy_keV);
    spectrum = ct_make_spectrum(cfg, materials);
    data = ct_forward_project(cfg, phantom, materials, spectrum);
    reconFBP = ct_reconstruct_fbp(cfg, data);
    [reconREG, history] = ...
        ct_reconstruct_regularized(cfg, data, reconFBP.poly);
    c_row=round(cfg.image.N/2);
    rows = c_row-7:c_row+7;
    avgRow = mean(reconREG(rows,:), 1);
    plot(phantom.x_mm,avgRow,':','LineWidth',1.6,'DisplayName',sprintf('spot=%dmm',dists(i)))
end
%ct_display_results(cfg, phantom, materials, spectrum, data, ...
%                   reconFBP, reconREG, history,false);
legend
%%
