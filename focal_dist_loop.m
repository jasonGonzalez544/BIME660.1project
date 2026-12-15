%% loop to get fwhm of us
close all
ds = [15,20,30,40,50];
ys = [1000, 2145, 3680];

y1 = figure;
ay1 = axes(y1);
hold(ay1, 'on')
y2 = figure;
hold on
ay2 = axes(y2);
hold(ay2, 'on')
y3 = figure;
hold on
ay3 = axes(y3);
hold(ay3, 'on')
for i=1:length(ds)
    bb = load(sprintf('C:\\Users\\jason\\Desktop\\medimageproj\\ dist_%d.mat',ds(i)));
    aa = bb.aa;
    plot(ay1 ,1:length(aa(ys(1),:)) ,aa(ys(1),:))
    plot(ay2 ,1:length(aa(ys(2),:)) ,aa(ys(2),:))
    plot(ay3 ,1:length(aa(ys(3),:)) ,aa(ys(3),:))
end
%%
%% loop to get fwhm of us
close all
ds = [25,35,45,55];
%ys = [1000, 2145, 3680];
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
    bb = load(sprintf('C:\\Users\\jason\\Desktop\\medimageproj\\ L15_%dmm.mat',ds(i)));
    aac = bb.aa;
    plot(ay1 ,aac(ys(1),:),'DisplayName',sprintf('f=%dmm',ds(i)))
    plot(ay2 ,aac(ys(2),:),'DisplayName',sprintf('f=%dmm',ds(i)))
    plot(ay3 ,aac(ys(3),:),'DisplayName',sprintf('f=%dmm',ds(i)))
end

title(ay1,'15mm deep point target')
legend(ay1)
title(ay2,'30mm deep point target')
legend(ay2)
title(ay3,'50mm deep point target')
legend(ay3)