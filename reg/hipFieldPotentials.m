function lfps = hipFieldPotentials(file, dSamp)

xml = LoadPar([file '.xml']);

a = memmapfile([file '.eeg'],'Format','int16');
a = reshape(a.data,xml.nChannels,[])';

if ~exist('dSamp','var')
    dSamp = 1;
end

b = double(a);

if dSamp ~= 1
    lfps = zeros(ceil(size(a,1)/dSamp),xml.nChannels);
    for ii = 1:xml.nChannels
        lfps(:,ii) = decimate(b(:,ii),dSamp);
    end
else
    lfps = b;
end