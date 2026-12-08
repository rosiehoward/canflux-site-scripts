% CanFlux_CFI_Figures_CanFluxSurvey_Fig6_v2.m
%
% Script to create CFI proposal figure 6, based on CanFlux survey responses.
%
% Rosie Howard
% 26 November 2026

% Section list:
%   0. Extract data from relevant spreadsheet
%   1a. (FIGURE 6a) Perceived need and interest.
%   1b. (FIGURE 6b) Most useful CanFlux services.
%   1c. (FIGURE 6c) Current challenges.


%% 0. Extract data from TSV file
clear;
fpath = '/Users/rosie/Documents/Micromet/CANFLUX_Database/Canadian_Flux_Sites/CanFlux';
addpath(genpath(fpath));

fname_24Nov2026 = 'CanFlux_Community_Survey_Responses_Downloaded_24Nov2026.tsv';   % Ameriflux + self-reported (not including proposed sites) -> for CFI proposal
w = warning('off', 'MATLAB:table:ModifiedAndSavedVarnames');
t = readtable(fullfile(fpath,fname_24Nov2026), "FileType","text",'Delimiter', '\t');                    % does not include proposed towers

% rename some table headers
t = renamevars(t, ["BasedOnWhatYouKnow_haveSeenOfCanFluxSoFar_HowNecessaryDoYouThin", ...
                   "BasedOnWhatYouKnow_haveSeenOfCanFluxSoFar_HowNecessaryDoYouTh_1", ...
                   "OnAScaleOf1_5_Overall_HowInterestedIn_enthusiasticAreYouAboutCa"], ...
                   ["Necessity_ResearchGroup_Institute", ...
                    "Necessity_CanFluxCommunity", ...
                    "OverallInterest"]);

%% 1. Perceived need and interest

categories_barh = {'Need for Canadian\newlineflux community','Need for own research\newlinegroup or institution','Overall interest\newlinein CanFlux'};
categories_necessity = {'Extremely necessary','Somewhat necessary','Neutral','Somewhat unnecessary','Not at all necessary','Not sure'};
categories_interest = {'5 (extremely)','4 (somewhat)','3 (neutral)','2 (somewhat not)','1 (extremely not)','Not sure'};
categories_all = {'Extremely','Somewhat','Neutral','Somewhat uninterested/unnecessary','Not at all interested/necessary','Not sure'};

n_totalResponses = length(t.FullName);

% overall perceived interest
ind_overallInterest = ~cellfun(@isempty,t.OverallInterest);
n_overallInterest = sum(ind_overallInterest);
cat_data = categorical(t.OverallInterest, categories_interest);
counts_interest = countcats(cat_data);
counts_interest_percent = (counts_interest./sum(counts_interest))*100;
summaryTable_interest = table(categories_interest', counts_interest_percent, 'VariableNames', {'Category', 'Count Interest'});

% necessary for research group
ind_necessityResearchGroup = ~cellfun(@isempty,t.Necessity_ResearchGroup_Institute);
n_necessityResearchGroup = sum(ind_necessityResearchGroup);
cat_data = categorical(t.Necessity_ResearchGroup_Institute, categories_necessity);
counts_necessity_RG = countcats(cat_data);
counts_necessity_RG_percent = (counts_necessity_RG./sum(counts_necessity_RG))*100;
summaryTable_necessityRG = table(categories_necessity', counts_necessity_RG_percent, ...
                            'VariableNames', {'Category', 'Count Necessity Group'});

% necessary for CanFlux
ind_necessityCanFlux = ~cellfun(@isempty,t.Necessity_CanFluxCommunity);
n_necessityCanFlux = sum(ind_necessityCanFlux);
cat_data = categorical(t.Necessity_CanFluxCommunity, categories_necessity);
counts_necessity_CanFlux = countcats(cat_data);
counts_necessity_CanFlux_percent = (counts_necessity_CanFlux./sum(counts_necessity_CanFlux))*100;
summaryTable_necessityCanFlux = table(categories_necessity', counts_necessity_CanFlux_percent, 'VariableNames', {'Category', 'Count Necessity CanFlux'});

% rename categories to match/for labels
summaryTable_necessityCanFlux.Category = renamecats(categorical(summaryTable_necessityCanFlux.Category), categories_necessity, categories_all);

% concatenate tables into one
summaryTable = [summaryTable_necessityCanFlux, summaryTable_necessityRG(:,end), summaryTable_interest(:,end)];

% merge rows
rows = find(ismember(string(summaryTable.Category), ["Somewhat uninterested/unnecessary", "Not at all interested/necessary"]));

% sum percentages directly (valid because both rows share the same group n)
summaryTable{rows(1), 2:end} = sum(summaryTable{rows, 2:end}, 1);

% rename the category and delete the second row
if iscategorical(summaryTable.Category)
    summaryTable.Category = renamecats(summaryTable.Category, string(summaryTable.Category(rows(1))), "Not interested/necessary");
else
    summaryTable.Category(rows(1)) = {'Not interested/necessary'};
end
summaryTable(rows(2), :) = [];


% Create stacked bar chart
countsMatrix = table2array(summaryTable(:, 2:end));

fig = figure(103);
clf(fig);
set(fig, 'Color', 'w', 'Position', [500 500 2000 1000]);

% tl = tiledlayout(3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
% ax1 = nexttile(1, [1 2]);
% subplot(2,2,1:2);

% Top subplot: height = 0.25 (25% of figure)
ax1 = subplot('Position', [0.10, 0.68, 0.85, 0.25]);

b = barh(countsMatrix', 'stacked', 'BarWidth', 0.8);

yticklabels(categories_barh);
set(gca, 'YDir', 'reverse');
set(gca, 'YGrid', 'off', 'XGrid', 'on', 'Box', 'off');

colors = ["#005B96"; ... % 1. Dark Blue (Extremely)
          "#6BA3CE"; ... % 3. Soft Light Blue (Neutral)
          "#9DB8CC"; ... % 4. Cool Blue-Grey (Somewhat uninterested/unnecessary)
          "#A6ACB2"; ... % 5. Medium Grey (Not at all interested/necessary)
          "#CCCCCC"];    % 6. Light Neutral Grey (Not sure)

% colors = {'#005B96', '#78AB30', '#C19A6B','#78AB30', '#C19A6B'};
% colors = ["#005B96"; ... % 1. Dark Blue (Extremely)
%           "#2E7BB4"; ... % 2. Medium-Dark Blue (Somewhat)
%           "#6BA3CE"; ... % 3. Soft Light Blue (Neutral)
%           "#9DB8CC"; ... % 4. Cool Blue-Grey (Somewhat uninterested/unnecessary)
%           "#A6ACB2"; ... % 5. Medium Grey (Not at all interested/necessary)
%           "#CCCCCC"];    % 6. Light Neutral Grey (Not sure)

% Loop through each stacked category (each Bar object in b)
for k = 1:length(b)
    b(k).FaceColor = colors{k}; % change face colours of bars
    b(k).EdgeColor = 'w';       % clean white divider between segments
    b(k).LineWidth = 1.2;       % width of line

    % add percentage-value labels to each stacked bar
    % Right edges of the segments in stack k
    xEnd = b(k).YEndPoints;
    % Width (percentage value) of each segment in stack k
    widths = b(k).YData;
    % Center x-position of each segment
    xMid = xEnd - (widths / 2);
    % Bar positions along the y-axis
    yPos = b(k).XEndPoints;
    
    % Use white text on dark blue segments (k <= 2) and black text on lighter segments
    if k <= 2
        txtColor = 'white';
    else
        txtColor = 'black';
    end
    
    for i = 1:numel(widths)
        % Only label segments >= 5% so narrow slices don't overlap
        if widths(i) >= 5
            text(xMid(i), yPos(i), sprintf('%.0f%%', widths(i)), ...
                 'HorizontalAlignment', 'center', ...
                 'VerticalAlignment', 'middle', ...
                 'Color', txtColor, ...
                 'FontWeight', 'bold', ...
                 'FontSize', 10);
        end
    end
end


% add labels, grid, and legend
xlabel('% of survey respondents', 'FontSize', 14); %, 'FontWeight', 'bold');
title(ax1,'(a) Perceived need and interest in CanFlux', 'FontSize', 15, 'FontWeight', 'bold');
ax1.TitleHorizontalAlignment = 'left';

ax = gca;
ax.YAxis.FontSize = 12;
% ax.FontSize = 12;              % Sets X-axis tick font size
% ax.YAxis.FontSize = 15;        % Increases category label font size independently
% ax.YAxis.FontWeight = 'bold';  % Optional: makes category names bold

% add numbers to bars
% x_tips = b(end).YEndPoints;    % In barh, YEndPoints stores the horizontal tip coordinates
% y_tips = b(end).XEndPoints;    % In barh, XEndPoints stores the vertical bar positions

n_samples = cat(1,n_necessityCanFlux,n_necessityResearchGroup,n_overallInterest);

% create formatted labels from your n_samples array (e.g., n_samples =)
nLabels = compose("n = %d", n_samples);

% set fixed x-position just past 100% and match y-positions to each bar
xPos = repmat(101.5, length(n_samples), 1);
yPos = 1:length(n_samples);

text(xPos, yPos, nLabels, ...
     'VerticalAlignment', 'middle', ...
     'HorizontalAlignment', 'left', ...
     'FontSize', 12);

% extend x-axis slightly past 100% so labels aren't clipped, while keeping ticks at 0-100
xlim([0 105]);
xticks(0:20:100);


legend(summaryTable.Category, ...
    'Location', 'northeast', ...
    'Color', [0.98 0.98 0.98], ...
    'EdgeColor', [0.7 0.7 0.7], ...
    'FontSize', 12, ...
    'NumColumns',2);

%% 1b. (FIGURE 6b) Most useful CanFlux services.

categories_all = {'Standardized data available to download/integrate with my own data',...
                            'Access to nationally standardized data processing pipeline',...
                            'Centralized location to store ancillary data (chambers, LAI, hydrology, etc.)',...
                            'Instrumentation support (spare instruments available for borrowing)',...
                            'Technical field support',...
                            'Data processing support',...
                            'Indigenous consultation and engagement support',...
                            'Coordinated data storage/server space',...
                            'Training opportunities'};

cat_labels = {'Standard downloadable data',...
              'National processing pipeline',...
              'Central ancillary data storage',...
              'Loaner instrumentation',...
              'Technical field support',...
              'Data processing support',...
              'Indigenous engagement support',...
              'Coordinated data storage',...
              'Training opportunities'};

% data collectors
usefulServices_dataCollector = t.WhatAspectsOfCanFluxSoundMostUsefulToYou_SpecificallyAsADataCol;

categories_dataCollector = {'Standardized data available to download/integrate with my own data',...
                            'Access to nationally standardized data processing pipeline',...
                            'Centralized location to store ancillary data (chambers, LAI, hydrology, etc.)',...
                            'Instrumentation support (spare instruments available for borrowing)',...
                            'Technical field support',...
                            'Data processing support',...
                            'Indigenous consultation and engagement support',...
                            'Coordinated data storage/server space',...
                            'Training opportunities'};

% filter out empty rows and convert to string array
nonEmptyResponses_collector = string(usefulServices_dataCollector(~cellfun(@isempty, usefulServices_dataCollector)));
n_respondents_collector = numel(nonEmptyResponses_collector);

% count occurrences of each category
counts = zeros(numel(categories_dataCollector), 1);
for k = 1:numel(categories_dataCollector)
    counts(k) = sum(contains(nonEmptyResponses_collector, categories_dataCollector{k}));
end

% % sort from highest count to lowest count (optional—remove these 2 lines to keep original order)
% [counts, sortIdx] = sort(counts, 'descend');
% plotLabels = categories_dataCollector(sortIdx);

% data users
usefulServices_dataUser = t.WhatAspectsOfCanFluxSoundMostUsefulToYou_SpecificallyAsADataUse;

categories_dataUser = {'Standardized data available to download/integrate with my own data',...
                            'Access to nationally standardized data processing pipeline',...
                            'Centralized location to store ancillary data (chambers, LAI, hydrology, etc.)',...
                            'Indigenous consultation and engagement support',...
                            'Coordinated data storage/server space',...
                            'Training opportunities'};

% filter out empty rows and convert to string array
nonEmptyResponses_user = string(usefulServices_dataUser(~cellfun(@isempty, usefulServices_dataCollector)));
n_respondents_user = numel(nonEmptyResponses_user);

% count occurrences and convert to percentages of each group's respondents
pct_collector = zeros(numel(categories_all), 1);
pct_user      = zeros(numel(categories_all), 1);

for k = 1:numel(categories_all)
    pct_collector(k) = (sum(contains(nonEmptyResponses_collector, categories_all{k})) / n_respondents_collector) * 100;
    pct_user(k)      = (sum(contains(nonEmptyResponses_user, categories_all{k})) / n_respondents_user) * 100;
end

% 4. Sort from highest to lowest based on Data Collector percentage
[pct_collector, sortIdx] = sort(pct_collector, 'descend');
pct_user   = pct_user(sortIdx);
plotLabels = cat_labels(sortIdx);

% create the horizontal bar chart
% fig = figure(104);
% clf(fig);
% set(fig, 'Color', 'w', 'Position', [500 500 500 400]);
% subplot(2,2,3);
% ax2 = nexttile(3, [2 1]);
% Bottom-left subplot: height = 0.45 (1.8x the top height)
ax2 = subplot('Position', [0.10, 0.10, 0.38, 0.45]);

b = barh([pct_collector pct_user], 'grouped','BarWidth',0.9);
b(1).FaceColor = '#005B96'; % Dark Blue for Data Collectors
b(1).EdgeColor = 'w';
% b(2).FaceColor = '#6BA3CE'; % Lighter Blue for Data Users
b(2).FaceColor = '#D96B00';
b(2).EdgeColor = 'w';

% format y-axis labels and order so highest bar is at the top
yticks(1:numel(plotLabels));
yticklabels(plotLabels);
set(gca, 'YDir', 'reverse');
set(gca, 'YGrid', 'off', 'XGrid', 'on', 'Box', 'off');

% add percentage labels and "not offered to data users" where Data User == 0
xOffset = 1.0;

for k = 1:numel(plotLabels)
    % Data Collector percentage label
    text(b(1).YEndPoints(k) + xOffset, b(1).XEndPoints(k), sprintf('%.0f%%', pct_collector(k)), ...
         'VerticalAlignment', 'middle', 'FontSize', 9);
     
    % Data User percentage label (or "not offered to data users" if 0)
    if pct_user(k) == 0
        text(xOffset, b(2).XEndPoints(k), 'not offered to data users', ...
             'VerticalAlignment', 'middle', 'FontAngle', 'italic', ...
             'Color', '#555555', 'FontSize', 10);
    else
        text(b(2).YEndPoints(k) + xOffset, b(2).XEndPoints(k), sprintf('%.0f%%', pct_user(k)), ...
             'VerticalAlignment', 'middle', 'FontSize', 9);
    end
end

% add count labels at the end of each bar and format plot
xlabel('% of survey respondents', 'FontSize', 14);
title(ax2,sprintf('(b) Most useful CanFlux services for data collectors and users'),'FontSize',15,'FontWeight', 'bold');
ax2.TitleHorizontalAlignment = 'left';

% text(counts + max(counts)*0.015, 1:numel(counts), string(counts), 'VerticalAlignment', 'middle');
% xlim([0, max(counts) * 1.12]);

legend({sprintf('Data Collectors (n = %d)', n_respondents_collector), ...
        sprintf('Data Users (n = %d)', n_respondents_user)}, ...
       'Location', 'southoutside', ...
       'Orientation', 'horizontal', ...
       'NumColumns',2, ...
       'FontSize',12);
xlim([0 100]);
xticks(0:20:100);
ax = gca;
ax.YAxis.FontSize = 12;
% grid on;


%% 1c. (FIGURE 6c) Current challenges.

% data collectors
categories_collector = {
    'Lack of or inadequate instrumentation', ...
    'Lack of travel funds', ...
    'Lack of technical/maintenance staff', ...
    'Lack of data scientists/processors', ...
    'Data storage and management issues', ...
    'Non-reproducible data processing methods', ...
    'Hesitancy/distrust of data-sharing networks'
};

labels_collector = {
    'Inadequate instrumentation', ...
    'Lack of travel funds', ...
    'Too few technical staff', ...
    'Too few data scientists', ...
    'Data storage / management', ...
    'Non-reproducible processing', ...
    'Distrust of networks'
};

challenges_dataCollector = t.WhatAreTheBiggestChallengesThatYouEncounterAsAFluxDataCollector;

% data users
categories_user = {
    'Long wait times for data from collaborators', ...
    'Non-standardized data across different locations/sites', ...
    'Missing metadata/fundamental site information'
};

labels_user = {
    'Long waits for data', ...
    'Non-standardized data', ...
    'Missing metadata'
};

challenges_dataUser = t.WhatChallengesDoYouGenerallyFaceOrAnticipateAsADataUser__select;

% filter non-empty responses for both groups
resp_collector = string(challenges_dataCollector(~cellfun(@isempty, challenges_dataCollector)));
resp_user      = string(challenges_dataUser(~cellfun(@isempty, challenges_dataUser)));

n_collector = numel(resp_collector);
n_user      = numel(resp_user);

% calculate percentages and sort EACH group independently (descending)
pct_collector = zeros(numel(categories_collector), 1);
for k = 1:numel(categories_collector)
    pct_collector(k) = (sum(contains(resp_collector, categories_collector{k})) / n_collector) * 100;
end
[pct_collector, idxC] = sort(pct_collector, 'descend');
labels_collector = labels_collector(idxC);

pct_user = zeros(numel(categories_user), 1);
for k = 1:numel(categories_user)
    pct_user(k) = (sum(contains(resp_user, categories_user{k})) / n_user) * 100;
end
[pct_user, idxU] = sort(pct_user, 'descend');
labels_user = labels_user(idxU);

% stack Data Collectors on top of Data Users
nC = numel(pct_collector);
nU = numel(pct_user);
all_pct    = [pct_collector; pct_user];
all_labels = [labels_collector(:); labels_user(:)];

% plot single horizontal bar chart with per-bar colors ('flat')
% figure;

% Bottom-right subplot: height = 0.45 (1.8x the top height)
ax3 = subplot('Position', [0.57, 0.10, 0.38, 0.45]);

b = barh(all_pct, 'FaceColor', 'flat', 'BarWidth', 0.7);
b.CData(1:nC, :)       = repmat(validatecolor('#005B96'), nC, 1); % Dark Blue (Collectors)
b.CData(nC+1:nC+nU, :) = repmat(validatecolor('#E67300'), nU, 1); % Darker Orange (Users)
b.EdgeColor = 'w';

% format y-axis labels and order so top bar is row 1
ax = gca;
yticks(1:(nC + nU));
yticklabels(all_labels);
ax.YDir = 'reverse';
ax.YAxis.FontSize = 12;
set(gca, 'YGrid', 'off', 'XGrid', 'on', 'Box', 'off');

% draw horizontal black dashed divider line between Collectors and Users
hold on;
yline(nC + 0.5, '--k', 'LineWidth', 1.5);

% add percentage labels at the end of every bar
xOffset = 1.5;
for k = 1:numel(all_pct)
    text(all_pct(k) + xOffset, k, sprintf('%.0f%%', all_pct(k)), ...
         'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left', 'FontSize', 9);
end

% create legend with sample sizes using dummy patches
h1 = patch(nan, nan, validatecolor('#005B96'), 'EdgeColor', 'w');
h2 = patch(nan, nan, validatecolor('#E67300'), 'EdgeColor', 'w');

legend([h1, h2], {sprintf('Data Collectors (n = %d)', n_collector), ...
                  sprintf('Data Users (n = %d)', n_user)}, ...
                            'Location', 'southoutside', ...
                            'Orientation', 'horizontal', ...
                            'FontSize',12);

% % create legend with sample sizes using dummy square markers
% h1 = plot(nan, nan, 's', 'MarkerFaceColor', '#005B96', 'MarkerEdgeColor', 'none', 'MarkerSize', 10);
% h2 = plot(nan, nan, 's', 'MarkerFaceColor', '#E67300', 'MarkerEdgeColor', 'none', 'MarkerSize', 10);
% legend([h1, h2], {sprintf('Data Collectors (n = %d)', n_collector), ...
%                   sprintf('Data Users (n = %d)', n_user)}, ...
%        'Location', 'southoutside', 'Orientation', 'horizontal');

xlabel('% of survey respondents', 'FontSize', 14);
title(ax3,'(c) Current challenges', 'FontSize', 15, 'FontWeight', 'bold');
ax3.TitleHorizontalAlignment = 'left';
xlim([0 100]);
xticks(0:20:100);
hold off;

save_fig6 = 0;   % 0 = no, 1 = yes

if save_fig6 == 1
        filetext = 'Fig6_CFI_CanFluxSurveySummary';
        saveplotpath = fullfile(fpath, 'SiteSummary','Full_proposal_Nov2026',filetext);
        type = 'png';
        im_res = 300;
        str_save = ['print -d' type ' -r' num2str(im_res) ' ' saveplotpath '.' type];
        eval(str_save);
end