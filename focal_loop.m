%% loop to get fwhm from aperture changes
close all
ds = [6,16,32,64];
% ys = [1000, 2145, 3680];
ys = [1617,3567,6166];

y1 = figure;
ay1 = axes(y1);
hold(ay1, 'on')
y2 = figure;
ay2 = axes(y2);
hold(ay2, 'on')
y3 = figure;
ay3 = axes(y3);
hold(ay3, 'on')
for i=1:length(ds)
    bb = load(sprintf('C:\\Users\\jason\\Desktop\\medimageproj\\ L15_%delem.mat',ds(i)));
    aac = bb.aa;
    plot(ay1 ,aac(ys(1),:),'DisplayName',sprintf('elements=%d',ds(i)))
    plot(ay2 ,aac(ys(2),:),'DisplayName',sprintf('elements=%d',ds(i)))
    plot(ay3 ,aac(ys(3),:),'DisplayName',sprintf('elements=%d',ds(i)))
end

title(ay1,'15mm deep point target')
legend(ay1)
title(ay2,'30mm deep point target')
legend(ay2)
title(ay3,'50mm deep point target')
legend(ay3)