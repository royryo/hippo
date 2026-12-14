function brianDecData(dec)

cd('F:\work\lustig\TADS');
d = dir();

%fs = 1250/dec;
frq = [4*2^.5-.01 8*2^.25];

for i = 6%3:numel(d)
    cd(d(i).name);
    d(i).name
    load('rec01_BehavElectrDataLFP.mat','Track','xml','Spike','Clu');
    f = dir('*.lfp');
    a = memmapfile(f(1).name,'Format','int16');
    a = reshape(a.data,xml.nChannels,[])';
    X = zeros(size(a,2),ceil(size(a,1)/dec));
    for j = 1:size(a,2)
        X(j,:) = decimate(double(a(:,j)),dec);
    end
    %X = zscore(filtHigh(X,1250/dec,2),0,2);
    sp = accumarray([Spike.totclu ceil(Spike.res/dec)],ones(size(Spike.totclu)));
    sp = uint8(sp(:,1:size(X,2)));
    if size(a,2) > 256
        a = a(:,1:255);
        sp(Clu.shank > 32,:) = [];
    else
        a = a(:,1:192);
        sp(Clu.shank > 24,:) = [];
    end
%     wt = zeros(size(X,2),size(X,1),round(log2(frq(2)/frq(1))*4)+1);
%     for j = 1:size(X,1)
%         wt(:,j,:) = cwt(X(j,:),[],1250/dec,'voicesperoctave',4,'frequencylimits',frq).';
%     end
%     vals = brianPort(Track,dec);
%     vals = vals(vals(:,4) == 1,:);
%     lapID = zeros(2,size(X,2));
%     for j = 1:size(vals,1)
%         inds = vals(j,1)+(0:vals(j,2));
%         lapID(1,inds) = j;
%         lapID(2,inds) = vals(j,3);
%     end
    %a1 = brianTestTrainSlim(wt,vals,3000,frq,9,dec,X);
    %[sig,A,W] = fastica(X(:,lapID(1,:) > 0),'approach','symm','g','tanh','a1',5,'maxNumIterations',200);
    save(['physDec' num2str(dec) '.mat'],'X','sp');%'lapID',,'a1','sig','A','W');
    cd('..');
end