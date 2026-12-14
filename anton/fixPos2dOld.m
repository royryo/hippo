function [posa,pos,vel,running] = fixPos2d(file,dSamp,mode)
%% take position info from whl file and preprocess it

if ~exist('dSamp','var')
    dSamp = 1;
end
if isstr(file)
    pos = importdata(file);
else
    pos = file;
end

pos(pos == -1) = nan;
reject = 0;
if exist('mode','var') && mode
    % thresh = 1.1;
    rad = pos(:,1:2)-pos(:,3:4);
    rad = sqrt(sum(rad.^2,2));
    reject = rad > 18; %thresh*median(rad);
    reject = imdilate(reject',[1 1 1])';
    pos(reject,3:4) = nan;
    for i = 1:2
        nanInds = find(~isnan(pos(:,i)));
        posa(:,i) = interp1(nanInds,pos(nanInds,i),linspace(1,size(pos,1),size(pos,1)/dSamp));
    end
    for i = 3:4
        nanInds = find(~isnan(pos(:,i)));
        posa(:,i) = posa(:,i-2) + interp1(nanInds,pos(nanInds,i)-pos(nanInds,i-2),...
            linspace(1,size(pos,1),size(pos,1)/dSamp))';
    end
% figure; plot(rad);
% f = find(rad > 1.2*median(rad));
% figure;subplot(211);plot(pos);hold all;plot(f,pos(f,3),'k');
% subplot(212);plot(rad);hold all;plot(f,rad(f));
else
    for i = 1:size(pos,2)
        reject = reject | min([0; diff(pos(:,i))],flipud([0; diff(flipud(pos(:,i)))])) < -20;
    end
    pos(reject,:) = nan;
    for i = 1:size(pos,2)
        nanInds = find(~isnan(pos(:,i)));
        posa(:,i) = interp1(nanInds,pos(nanInds,i),linspace(1,size(pos,1),size(pos,1)/dSamp));
    end
end
%plot(posa(:,1:2)-posa(:,3:4));return
pos = posa;
%posa = pos;
if nargout > 1
    nanInds = double(any(isnan(pos),2));%(:,1)) | isnan(pos(:,3)));
    sz = round(size(pos,1)/2);nanInds(sz:end) = nanInds(sz:end)*2;
    for i = 1:size(pos,2)
        pos(nanInds == 1,i) = pos(find(nanInds == 1, 1, 'last' )+1,i);
        pos(nanInds == 2,i) = pos(find(nanInds == 2,1)-1,i);
    end
%   if dSamp > 1
%       for i = 1:size(pos,2)
%           posDec(:,i) = decimate(pos(:,i),dSamp);
%       end
%       pos = posDec;
%   end
    if 0 % size(pos,2) > 2
        vel = angVel(pos);
    else
        posf = filtLow(pos',1250/32/dSamp,1)';
        vel = sqrt(sum(diff(posf(:,1:2)).^2,2));
    end
    % if 1250/32/dSamp >= 4
    %     vel = filtLow(vel',1250/32/dSamp,2)';
    % else
    %     vel = vel;
    % end
end
return

fs = 1250/32;
if isstr(file)
    pos = importdata(file);
else
    pos = file;
end

pos(pos == -1) = nan;
reject = 0;
for i = 1:size(pos,2)
    reject = reject | min([0; diff(pos(:,i))],flipud([0; diff(flipud(pos(:,i)))])) < -20;
end
pos(reject,:) = nan;
for i = 1:size(pos,2)
    nanInds = find(~isnan(pos(:,i)));
    pos(1,i) = pos(nanInds(1),i);
    pos(:,i) = interp1(nanInds,pos(nanInds,i),1:size(pos,1),'linear');
    nanInds = find(~isnan(pos(:,i)));
    inds = [max(1,nanInds(1)-1) min(size(pos,1),nanInds(end)+1)];
    pos(1:inds(1),i) = pos(nanInds(1),i);
    pos(inds(2):end,i) = pos(nanInds(end),i);
    posF(:,i) = filtLow(pos(:,i),fs,2);
end
running = sqrt(diff(posF(:,1)).^2 + diff(posF(:,2)).^2);
running = running*fs; %cm/s
% running = filtLow(running,fs,2);
pos = bsxfun(@minus,pos,min(pos));
pos = bsxfun(@rdivide,pos,max(pos));
if exist('bins','var')
    pos = max(1,ceil(pos*bins));
end