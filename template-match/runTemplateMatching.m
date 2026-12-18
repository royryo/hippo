function runTemplateMatching(FileBase)

Par = LoadPar([FileBase '.xml']);

DatFileName = [FileBase '.dat'];
MaxDatSamples = FileLength(DatFileName) / 2 / Par.nChannels;
mmap = memmapfile(DatFileName, ...
    'format', {'int16' [Par.nChannels MaxDatSamples] 'x'}, ...
    'offset', 0, ...
    'repeat', 1);

nSpkSamples = 32;
rSmpls = floor(nSpkSamples / 2);
lSmpls = nSpkSamples - floor(nSpkSamples / 2) - 1;

maxG = 0;
r = 16;

spl = floor(0.5 * ceil(MaxDatSamples / r)) * r;

for ii = 1:Par.nElecGps-1
    channels = Par.ElecGp{ii} + 1;
    nChannels = numel(channels);

    g = LoadClu([FileBase '.clu.' num2str(ii)]);
    fid = fopen([FileBase '.res.' num2str(ii)],'r');
    t = fscanf(fid, '%d'); 
    
    indx = (g > 1);
    g = g(indx);
    t = t(indx);
    
    Spk = LoadSpk([FileBase '.spk.' num2str(ii)],nChannels);
    Spk = Spk(:,:,indx);
    Spk = double(Spk);

    ug = unique(g);
    gug = maxG + (1:numel(ug));
    maxG = maxG + numel(ug);

    X0 = double(mmap.Data.x(channels,:));

    for jj = 1:numel(ug)
        X = X0;
        id = ug(jj);

        % temp = t(g==id);
        % template = nanmean(Spk(:,:,g==id),3);
        temp = t(g == id);
        template = nanmean(Spk(:,:,g == id & t <= spl),3);
        nSpk = numel(temp);
        
        sta1 = zeros(nSpk, nChannels, nSpkSamples);
        sta2 = zeros(nSpk, nChannels, nSpkSamples);
        for k = 1:nSpk
            idx = temp(k)-lSmpls:temp(k)+rSmpls;
            sta1(k,:,:) = X0(:,idx);
            X(:,idx) = X(:,idx) - template;
            sta2(k,:,:) = X(:,idx);
        end

        rmX = zeros(nChannels, ceil(size(X, 2) / r));
        for k = 1:nChannels
            rmX(k,:) = decimate(X(k,:), r);
        end

        save(['template-match/' FileBase '.cell.' num2str(gug(jj)) '.mat'], 'rmX', 'sta1', 'sta2')
    end
end

end