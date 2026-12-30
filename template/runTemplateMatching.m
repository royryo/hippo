function runTemplateMatching(FileBase)

Par = LoadPar([FileBase '.xml']);

DatFileName = [FileBase '.dat'];
MaxDatSamples = FileLength(DatFileName) / 2 / Par.nChannels;

mmap = memmapfile(DatFileName, ...
    'format', {'int16' [Par.nChannels MaxDatSamples] 'x'}, ...
    'offset', 0, ...
    'repeat', 1);

nSpkSamples = 32;
rSamples = floor(nSpkSamples / 2);
lSamples = nSpkSamples - floor(nSpkSamples / 2) - 1;

dSamp = 16;

for ii = 1:(Par.nElecGps - 1)
    channels = Par.ElecGp{ii} + 1;
    nChannels = numel(channels);

    clu = LoadClu([FileBase '.clu.' num2str(ii)]);
    t = LoadRes([FileBase '.res.' num2str(ii)]); 

    ind = clu > 1;
    clu = clu(ind);
    t = t(ind);

    % Spk = LoadSpk([FileBase '.spk.' num2str(ii)],nChannels);
    % Spk = Spk(:,:,ind);

    ids = unique(clu);
    nCells = numel(ids);

    raw = double(mmap.Data.x(channels,:));

    for jj = 1:nCells
        X = raw;

        id = ids(jj);
        ind = clu == id & (t - lSamples >= 1 & t + rSamples <= size(raw, 2));
        tCell = t(ind);
        
        % template = nanmean(Spk(:,:,ind), 3);
        nSpk = numel(tCell);
               
        for k = 1:nSpk
            ind = (tCell(k) - lSamples):(tCell(k) + rSamples);
            
            % X(:,ind) = X(:,ind) - template;
            X(:,ind) = raw(:,ind(1)) + ... 
                (raw(:,ind(end)) - raw(:,ind(1))) .* ... 
                linspace(0, 1, numel(ind));
        end
        
        sta1 = zeros(nSpk, nChannels, nSpkSamples);
        sta2 = zeros(nSpk, nChannels, nSpkSamples);
        for k = 1:nSpk
            ind = (tCell(k) - lSamples):(tCell(k) + rSamples);

            sta1(k,:,:) = raw(:,ind);
            sta2(k,:,:) = X(:,ind);
        end

        rmX = zeros(nChannels, ceil(size(X, 2) / dSamp));
        for k = 1:nChannels
            rmX(k,:) = decimate(X(k,:), dSamp);
        end

        save(['template/one/' FileBase '.cell.' num2str(ii) '.' num2str(id) '.mat'], 'rmX', 'sta1', 'sta2')
    end
end

end
