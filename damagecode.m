%% Microtubule damage site detection and characterization code
% Written by Laura Richardson
% Zanic Lab, Vanderbilt University
% Updated on 09-19-23
%Goal: Determine locations of microtubule lattice damage sites from
%intensity data aquired using TIRF microscopy. Input linescan intensity
%data from FIJI. Represent results as a distribution of damage lengths
%along with intensity values at site. 
%% Loading microtubule intensity data from FIJI
clear 
clc
%INPUT DATA: Draw 10 linescans across microtubules in a field of view with microtublue ends excluded. 

%Create vectors
MT1=readmatrix("MT1.csv");
MT2=readmatrix("MT2.csv");
MT3=readmatrix("MT3.csv");
MT4=readmatrix("MT4.csv");
MT5=readmatrix("MT5.csv");
MT6=readmatrix("MT6.csv");
MT7=readmatrix("MT7.csv");
MT8=readmatrix("MT8.csv");
MT9=readmatrix("MT9.csv");
MT10=readmatrix("MT10.csv");

%% Background normalization
%Input background data
BG=readmatrix("BG.csv");
%Normalize
Norm1 = MT1(:,3)./(BG(2,3));Norm2 = MT2(:,3)./(BG(3,3));
Norm3 = MT3(:,3)./(BG(4,3));Norm4 = MT4(:,3)./(BG(5,3));Norm5 = MT5(:,3)./(BG(6,3));
Norm6 = MT6(:,3)./(BG(7,3));Norm7 = MT7(:,3)./(BG(8,3));Norm8 = MT8(:,3)./(BG(9,3));
Norm9 = MT9(:,3)./(BG(10,3));Norm10 = MT10(:,3)./(BG(11,3));

%Find mean normalized intensity of MT
MN1=mean(Norm1);MN2=mean(Norm2);MN3=mean(Norm3);MN4=mean(Norm4);MN5=mean(Norm5);
MN6=mean(Norm6);MN7=mean(Norm7);MN8=mean(Norm8);MN9=mean(Norm9);MN10=mean(Norm10);

%Find standard deviation of mean normalized MT intensity
SdN1=std(MT1(:,3))./(BG(2,3));SdN2=std(MT2(:,3))./(BG(3,3));SdN3=std(MT3(:,3))./(BG(4,3));SdN4=std(MT4(:,3))./(BG(5,3));SdN5=std(MT5(:,3))./(BG(6,3));
SdN6=std(MT6(:,3))./(BG(7,3));SdN7=std(MT7(:,3))./(BG(8,3));SdN8=std(MT8(:,3))./(BG(9,3));SdN9=std(MT9(:,3))./(BG(10,3));SdN10=std(MT10(:,3))./(BG(11,3));

%% Damage detection 
% Damage site 1.5 std deviations from mean normailzed intensity and at
% least 3 contiguous pixels

%Subtract 1.5 times the std. dev. from normalized mean of MT intensity
T1=MN1-1.5.*SdN1;T2=MN2-1.5.*SdN2;T3=MN3-1.5.*SdN3;T4=MN4-1.5.*SdN4;T5=MN5-1.5.*SdN5;
T6=MN6-1.5.*SdN6;T7=MN7-1.5.*SdN7;T8=MN8-1.5.*SdN8;T9=MN9-1.5.*SdN9;T10=MN10-1.5.*SdN10;

%Subtract transformed values (1.5 times std dev subtacted) from normalized
%intensities
F1=Norm1-T1;F2=Norm2-T2;F3=Norm3-T3;F4=Norm4-T4;F5=Norm5-T5;
F6=Norm6-T6;F7=Norm7-T7;F8=Norm8-T8;F9=Norm9-T9;F10=Norm10-T10;

%Find negative values
r1 = find(F1<0);r2 = find(F2<0);r3= find(F3<0);r4 = find(F4<0);
r5 = find(F5<0);r6 = find(F6<0);r7 = find(F7<0);r8 = find(F8<0);
r9 = find(F9<0);r10 = find(F10<0);

%Pull indices from normalized MT intensity vectors
for i=1:length(r1)
    damage1(i)=[Norm1(r1(i))];
end
for i=1:length(r2)
    damage2(i)=[Norm2(r2(i))];
end
for i=1:length(r3)
    damage3(i)=[Norm3(r3(i))];
end
for i=1:length(r4)
    damage4(i)=[Norm4(r4(i))];
end
for i=1:length(r5)
    damage5(i)=[Norm5(r5(i))];
end
for i=1:length(r6)
    damage6(i)=[Norm6(r6(i))];
end
for i=1:length(r7)
    damage7(i)=[Norm7(r7(i))];
end
for i=1:length(r8)
    damage8(i)=[Norm8(r8(i))];
end
for i=1:length(r9)
    damage9(i)=[Norm9(r9(i))];
end
for i=1:length(r10)
    damage10(i)=[Norm10(r10(i))];
end
%% SSNA1
%Create vectors
ssna1=readmatrix("ssna1.csv");
ssna2=readmatrix("ssna2.csv");
ssna3=readmatrix("ssna3.csv");
ssna4=readmatrix("ssna4.csv");
ssna5=readmatrix("ssna5.csv");
ssna6=readmatrix("ssna6.csv");
ssna7=readmatrix("ssna7.csv");
ssna8=readmatrix("ssna8.csv");
ssna9=readmatrix("ssna9.csv");
ssna10=readmatrix("ssna10.csv");


%Input background data
BGssna=readmatrix("BGssna.csv");
%Normalize
Norm1ssna = ssna1(:,3)./(BGssna(2,3));Norm2ssna = ssna2(:,3)./(BGssna(3,3));
Norm3ssna = ssna3(:,3)./(BGssna(4,3));Norm4ssna = ssna4(:,3)./(BGssna(5,3));Norm5ssna = ssna5(:,3)./(BGssna(6,3));
Norm6ssna = ssna6(:,3)./(BGssna(7,3));Norm7ssna = ssna7(:,3)./(BGssna(8,3));
Norm8ssna = ssna8(:,3)./(BGssna(9,3));Norm9ssna = ssna9(:,3)./(BGssna(10,3));Norm10ssna = ssna10(:,3)./(BGssna(11,3));


%Find mean normalized intensity of SSNA1
SMN1 = mean(Norm1ssna);SMN2 = mean(Norm2ssna);
SMN3 = mean(Norm3ssna);SMN4 = mean(Norm4ssna);SMN5 = mean(Norm5ssna);
SMN6 = mean(Norm6ssna);SMN7 = mean(Norm7ssna);
SMN8 = mean(Norm8ssna);SMN9 = mean(Norm9ssna);SMN10 = mean(Norm10ssna);

%Find standard deviation of mean normalized SSNA1 intensity
SSdN1=std(Norm1ssna);SSdN2=std(Norm2ssna);SSdN3=std(Norm3ssna);SSdN4=std(Norm4ssna);SSdN5=std(Norm5ssna);
SSdN6=std(Norm6ssna);SSdN7=std(Norm7ssna);SSdN8=std(Norm8ssna);SSdN9=std(Norm9ssna);SSdN10=std(Norm10ssna);
% Protein present if tubulin intensity +2 std deviations from mean normailzed intensity
ST1=SMN1+2.*SSdN1;ST2=SMN2+2.*SSdN2;ST3=SMN3+2.*SSdN3;ST4=SMN4+2.*SSdN4;ST5=SMN5+2.*SSdN5;
ST6=SMN6+2.*SSdN6;ST7=SMN7+2.*SSdN7;ST8=SMN8+2.*SSdN8;ST9=SMN9+2.*SSdN9;ST10=SMN10+2.*SSdN10;
%Pull ssna1 normalized intensities at holes
for i=1:length(r1)
    s1(i)=[Norm1ssna(r1(i))];
end
for i=1:length(r2)
    s2(i)=[Norm2ssna(r2(i))];
end
for i=1:length(r3)
    s3(i)=[Norm3ssna(r3(i))];
end
for i=1:length(r4)
    s4(i)=[Norm4ssna(r4(i))];
end
for i=1:length(r5)
    s5(i)=[Norm5ssna(r5(i))];
end
for i=1:length(r6)
    s6(i)=[Norm6ssna(r6(i))];
end
for i=1:length(r7)
    s7(i)=[Norm7ssna(r7(i))];
end
for i=1:length(r8)
    s8(i)=[Norm8ssna(r8(i))];
end
for i=1:length(r9)
    s9(i)=[Norm9ssna(r9(i))];
end
for i=1:length(r10)
    s10(i)=[Norm10ssna(r10(i))];
end

%Subtract transformed values (1.5 times std dev subtacted) from normalized
%intensities at holes
SF1=s1-ST1;SF2=s2-ST2;SF3=s3-ST3;SF4=s4-ST4;SF5=s5-ST5;
SF6=s6-ST6;SF7=s7-ST7;SF8=s8-ST8;SF9=s9-ST9;SF10=s10-ST10;
%Binarize transformed SSNA1 intensity (1=present/positive, 0=negative)
for i=1:length(SF1)
    if SF1(i)>0
        SF1(i)=1;
    else 
        SF1(i)=0;
    end
    sf1(i)=[SF1(i)];
end
for i=1:length(SF2)
    if SF2(i)>0
        SF2(i)=1;
    else 
        SF2(i)=0;
    end
    sf2(i)=[SF2(i)];
end
for i=1:length(SF3)
    if SF3(i)>0
        SF3(i)=1;
    else 
        SF3(i)=0;
    end
    sf3(i)=[SF3(i)];
end
for i=1:length(SF4)
    if SF4(i)>0
        SF4(i)=1;
    else 
        SF4(i)=0;
    end
    sf4(i)=[SF4(i)];
end
for i=1:length(SF5)
    if SF5(i)>0
        SF5(i)=1;
    else 
        SF5(i)=0;
    end
    sf5(i)=[SF5(i)];
end
for i=1:length(SF6)
    if SF6(i)>0
        SF6(i)=1;
    else 
        SF6(i)=0;
    end
    sf6(i)=[SF6(i)];
end
for i=1:length(SF7)
    if SF7(i)>0
        SF7(i)=1;
    else 
        SF7(i)=0;
    end
    sf7(i)=[SF7(i)];
end
for i=1:length(SF8)
    if SF8(i)>0
        SF8(i)=1;
    else 
        SF8(i)=0;
    end
    sf8(i)=[SF8(i)];
end
for i=1:length(SF9)
    if SF9(i)>0
        SF9(i)=1;
    else 
        SF9(i)=0;
    end
    sf9(i)=[SF9(i)];
end
for i=1:length(SF10)
    if SF10(i)>0
        SF10(i)=1;
    else 
        SF10(i)=0;
    end
    sf10(i)=[SF10(i)];
end

%Concatenate: index of hole position, MT normalized intensity at hole,
%ssna1 filled (1 yes 0 no), normalized ssna1 intensity
d1=[r1,damage1',s1',sf1'];
d2=[r2,damage2',s2',sf2'];
d3=[r3,damage3',s3',sf3'];
d4=[r4,damage4',s4',sf4'];
d5=[r5,damage5',s5',sf5'];
d6=[r6,damage6',s6',sf6'];
d7=[r7,damage7',s7',sf7'];
d8=[r8,damage8',s8',sf8'];
d9=[r9,damage9',s9',sf9'];
d10=[r10,damage10',s10',sf10'];

damagesite_data=[d1;d2;d3;d5;d6;d7;d8;d9;d10];
