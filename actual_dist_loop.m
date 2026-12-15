
rng(7);  % makes the quantum-noise realization reproducible

DSO = [400,500,600,700,800];
figure
hold on
for i = 1:length(DSO)
    cfg.scanner.DSO_mm = DSO(i);
    cfg.scanner.DSD_mm = 1200;
    cfg.scanner.magnification = cfg.scanner.DSD_mm / cfg.scanner.DSO_mm;
    cfg.geometry.detectorFOVatIso_mm = ...
    cfg.detector.width_mm / cfg.scanner.magnification;
    cfg = ct_default_config();

    phantom = ct_make_phantom(cfg);

    materials = ct_material_attenuation(cfg.physics.energy_keV);
    spectrum = ct_make_spectrum(cfg, materials);
    data = ct_forward_project(cfg, phantom, materials, spectrum);
    reconFBP = ct_reconstruct_fbp(cfg, data);
    [reconREG, history] = ...
        ct_reconstruct_regularized(cfg, data, reconFBP.poly);
    c_row=round(cfg.image.N/2);
    rows = c_row-5:c_row+5;
    avgRow = mean(reconREG(rows,:), 1);
    plot(phantom.x_mm,avgRow,':','LineWidth',1.6,'DisplayName',sprintf('DSO=%dmm',DSO(i)))
end
%ct_display_results(cfg, phantom, materials, spectrum, data, ...
%                   reconFBP, reconREG, history,false);
legend
%%
