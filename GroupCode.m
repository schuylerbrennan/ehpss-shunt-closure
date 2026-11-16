clear all;
Name = 'Sham'; 
sO = strcat('FluidInput_', Name, '.mat');
load(sO); 

% load variable regardless of its name
tmp = load(sO);
f = fieldnames(tmp);
DataOut = tmp.(f{1});  

conn = DataOut.connectivity;
terminals = DataOut.TermVes;
rin = DataOut.rin;
len = DataOut.lengths;

conn_shifted = conn + 1;
terminals_shifted = terminals + 1;

edges = [];
for i = 1:size(conn_shifted,1)
    parent = conn_shifted(i,1);
    for j = 2:size(conn_shifted,2)
        dau = conn_shifted(i,j);
        if dau > 1  
            edges = [edges; parent, dau];
        end

    end
end
G    = digraph(edges(:,1), edges(:,2));
root = 1;
Daughter = successors(G, root);  % expected two daughter from 0

% Get radii of those daughter
r1 = rin(Daughter(1));
r2 = rin(Daughter(2));

if r1 < r2
    small_branch = Daughter(1);
    large_branch = Daughter(2);
else
    small_branch = Daughter(2);
    large_branch = Daughter(1);
end
BrachID = small_branch - 1;
DataOut.BrachID = small_branch - 1;

brachio_node = DataOut.BrachID + 1;
brachio_daughter = successors(G, brachio_node);

% get their radii
r_b1 = len(brachio_daughter(1));
r_b2 = len(brachio_daughter(2));

if r_b1 < r_b2
    brachi_node = brachio_daughter(1);
else
    brachi_node = brachio_daughter(2);
end

Brachio2Vessel = brachi_node - 1;
carotids       = successors(G, Brachio2Vessel+1);

% pick first or 2nd  carotid 
carotid = carotids(2) - 1;
DataOut.CarotidID = carotid;

% optionally save
save(sO, 'DataOut');

% === Group 1: smaller-radius branch node only
group1 = small_branch - 1;

% === Group 2: subtree of smaller-radius branch
group2 = bfsearch(G, small_branch);
group2 = setdiff(group2, small_branch);
group2 = sort(group2 - 1);

large_Daughter = successors(G, large_branch);

% get their radii
r_largeDaughter1 = rin(large_Daughter(1));
r_largeDaughter2 = rin(large_Daughter(2));

if r_largeDaughter1 > r_largeDaughter2
    descending_vessel = large_Daughter(1) - 1;  % shift back to original indexing
    subclavian_vessel = large_Daughter(2) - 1;
else
    descending_vessel = large_Daughter(2) - 1;
    subclavian_vessel = large_Daughter(1) - 1;
end

DataOut.DescAoID = descending_vessel;
DataOut.SubclavID = subclavian_vessel;

save(sO, 'DataOut');

max_terminals = -1;
main_subtree = [];

for i = 1:length(large_Daughter)
    node = large_Daughter(i);
    subtree = bfsearch(G, node);
    term_count = sum(ismember(subtree, terminals_shifted));
    if term_count > max_terminals
        max_terminals = term_count;
        main_subtree  = subtree;
    end
end

% Group 3: 
group3 = sort(main_subtree - 1);

% Group 4: 
full_large_subtree = bfsearch(G, large_branch);
remaining = setdiff(full_large_subtree, main_subtree);
group4 = unique([remaining; root]) - 1;  % include root (vessel 0)

allGroups = {group1, group2, group3, group4};

DataOut.Groups.Group1 = reshape(group4, 1, []);
DataOut.Groups.Group2 = reshape(group3, 1, []);
DataOut.Groups.Group3 = reshape(group1, 1, []);
DataOut.Groups.Group4 = reshape(group2, 1, []);

for i = 1:4
    g = DataOut.Groups.(['Group' num2str(i)]);
    str = strjoin(string(g), ',');
end

% Save terminal vessels by group in a nested structure
DataOut.TerminalGroups.Group1 = intersect(DataOut.Groups.Group1, terminals);
DataOut.TerminalGroups.Group2 = intersect(DataOut.Groups.Group2, terminals);
DataOut.TerminalGroups.Group3 = intersect(DataOut.Groups.Group3, terminals);
DataOut.TerminalGroups.Group4 = intersect(DataOut.Groups.Group4, terminals);

for i = 1:4
    t = DataOut.TerminalGroups.(['Group' num2str(i)]);
    str = strjoin(string(t), ',');
end

AAoID = 0;  % original numbering
DataOut.AAoID = AAoID;

% store as Data in the .mat
data = DataOut;
save(sO, 'data');

%to save each as a different .mat
save('AAoID.mat', 'AAoID');
save('DescAoID.mat', 'descending_vessel');
save('SubclavID.mat', 'subclavian_vessel');
save('BrachID.mat', 'BrachID');
save('CarotidID.mat', 'carotid');

