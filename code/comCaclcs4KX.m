%% Running vantage_com function for KX and UD

% Paths are relative to code/ -- run this script from that directory.
mydir = '../data/COM Pose files/KX Pose files';
resDir = '../results';
cd(mydir)
myDir = dir('*.pose');
% myDir(1) = []; myDir(1) = [];
mass = 91.6;
myComList = struct();
Hip = 370;
Shoulder = 450;

for i=1:length(myDir)
%     myPose = fullfile(myDir(i).folder,myDir(i).name);
    cd(mydir)
    myPose = myDir(i).name;
    [com3d, com2bb, com2bbMean] = vantage_com(myPose,'off','male', mass, 54, Shoulder, Hip);
    myComList(i).rider = 'KX';
    myComList(i).poseFile = myDir(i).name;
    myComList(i).com2bbMean = com2bbMean;
end

myTable = struct2table(myComList);
cd(resDir)
writetable(myTable,'com2bbKX.csv');

%% FOR UD
% Paths are relative to code/ -- run this script from that directory.
mydir = '../data/COM Pose files/UD Pose files';
resDir = '../results';
cd(mydir)
myDir = dir('*.pose');
% myDir(1) = []; myDir(1) = [];
myComList = struct();
mass = 78.8;
Hip = 296;
Shoulder = 411;

for i=1:length(myDir)
%     myPose = fullfile(myDir(i).folder,myDir(i).name);
    cd(mydir)
    myPose = myDir(i).name;
    [com3d, com2bb, com2bbMean] = vantage_com(myPose,'off','male', mass, 54, Shoulder, Hip);
    myComList(i).rider = 'UD';
    myComList(i).poseFile = myDir(i).name;
    myComList(i).com2bbMean = com2bbMean;
end

myTable = struct2table(myComList);
cd(resDir)
writetable(myTable,'com2bbUD.csv');

