% CanFlux_CFI_Figures_CanFluxSurvey_Fig7_v3.m
%
% Script to create CFI proposal figure 6, based on CanFlux survey responses.
%
% Rosie Howard
% 26 November 2026

% Section list:
%   0. Extract data from relevant spreadsheet
%   1a. (FIGURE 6a) Perceived need and interest.
%   1b. (FIGURE 6b) Most useful CanFlux services. --> REMOVE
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
set(fig, 'Color', 'w', 'Position', [100 100 1600 600]); % other horizontal bar chart (fig 6 has [100 100 1500 600])

% tl = tiledlayout(3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
% ax1 = nexttile(1, [1 2]);
% subplot(2,2,1:2);

% Top subplot: height = 0.25 (25% of figure)
% ax1 = subplot('Position', [0.10, 0.68, 0.85, 0.25]);
ax1 = subplot(1,2,1);

b = barh(countsMatrix', 'stacked', 'BarWidth', 0.55);

n_samples = cat(1,n_necessityCanFlux,n_necessityResearchGroup,n_overallInterest);
% create formatted labels from your n_samples array (e.g., n_samples =)
nLabels = compose("n = %d", n_samples);
categories_barh_with_n = compose("%s (%s)", string(categories_barh(:)), nLabels(:));
% categories_barh_with_n = compose("%s\\newline(%s)", string(categories_barh(:)), nLabels(:));

yticklabels(categories_barh_with_n);
% yticklabels(categories_barh);
set(gca, 'YDir', 'reverse');
set(gca, 'YGrid', 'off', 'XGrid', 'on', 'Box', 'off');
yticks(1:3);
ylim([0.55, 3.45]); % Bar edges are at 0.65 and 3.35 (leaves a clean 0.10 margin)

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
                 'FontSize', 14);
        end
    end
end


% add labels, grid, and legend
xlabel('% of survey respondents', 'FontSize', 16); %, 'FontWeight', 'bold');
title(ax1,'(a) Perceived need and interest in CanFlux', 'FontSize', 20, 'FontWeight', 'bold');
ax1.TitleHorizontalAlignment = 'left';

ax = gca;
ax.YAxis.FontSize = 16;
ax.YAxis.TickLength = [0 0]; 
ax.XAxis.FontSize = 14;

% ax.FontSize = 12;              % Sets X-axis tick font size
% ax.YAxis.FontSize = 15;        % Increases category label font size independently
% ax.YAxis.FontWeight = 'bold';  % Optional: makes category names bold

% add numbers to bars
% x_tips = b(end).YEndPoints;    % In barh, YEndPoints stores the horizontal tip coordinates
% y_tips = b(end).XEndPoints;    % In barh, XEndPoints stores the vertical bar positions

% n_samples = cat(1,n_necessityCanFlux,n_necessityResearchGroup,n_overallInterest);
% 
% % create formatted labels from your n_samples array (e.g., n_samples =)
% nLabels = compose("n = %d", n_samples);

% set fixed x-position just past 100% and match y-positions to each bar
% xPos = repmat(101.5, length(n_samples), 1);
% yPos = 1:length(n_samples);
% 
% text(xPos, yPos, nLabels, ...
%      'VerticalAlignment', 'middle', ...
%      'HorizontalAlignment', 'left', ...
%      'FontSize', 12);

% extend x-axis slightly past 100% so labels aren't clipped, while keeping ticks at 0-100
xlim([0 105]);
xticks(0:20:100);


legend(summaryTable.Category, ...
    'Location', 'southoutside', ...
    'Color', [0.98 0.98 0.98], ...
    'EdgeColor', [0.7 0.7 0.7], ...
    'FontSize', 14, ...
    'NumColumns',3);

%% new figure 7b: Combined Figure: Top Services & Challenges (> 2/3) with Transparent Challenges Bars

cutoff = (2/3) * 100; % 66.67% threshold

% --- 1. Process 1b: Most Useful CanFlux Services ---
categories_1b = {
    'Standardized data available to download/integrate with my own data', ...
    'Access to nationally standardized data processing pipeline', ...
    'Centralized location to store ancillary data (chambers, LAI, hydrology, etc.)', ...
    'Instrumentation support (spare instruments available for borrowing)', ...
    'Technical field support', ...
    'Data processing support', ...
    'Indigenous consultation and engagement support', ...
    'Coordinated data storage/server space', ...
    'Training opportunities'
};

labels_1b = {
    'Standardized downloadable data', ...
    'National processing pipeline', ...
    'Central ancillary data storage', ...
    'Loaner instrumentation', ...
    'Technical field support', ...
    'Data processing support', ...
    'Indigenous engagement support', ...
    'Coordinated data storage', ...
    'Training opportunities'
};

raw_col_1b  = t.WhatAspectsOfCanFluxSoundMostUsefulToYou_SpecificallyAsADataCol;
raw_user_1b = t.WhatAspectsOfCanFluxSoundMostUsefulToYou_SpecificallyAsADataUse;

resp_col_1b  = string(raw_col_1b(~cellfun(@isempty, raw_col_1b)));
resp_user_1b = string(raw_user_1b(~cellfun(@isempty, raw_user_1b)));

n_col_1b  = numel(resp_col_1b);
n_user_1b = numel(resp_user_1b);

pct_col_1b  = zeros(numel(categories_1b), 1);
pct_user_1b = zeros(numel(categories_1b), 1);

for k = 1:numel(categories_1b)
    pct_col_1b(k)  = (sum(contains(resp_col_1b, categories_1b{k})) / n_col_1b) * 100;
    pct_user_1b(k) = (sum(contains(resp_user_1b, categories_1b{k})) / n_user_1b) * 100;
end

% Keep 1b categories where EITHER Data Collectors OR Data Users > 2/3
keep_1b   = (pct_col_1b > cutoff) | (pct_user_1b > cutoff);
labels_s  = labels_1b(keep_1b)';
col_s     = pct_col_1b(keep_1b);
user_s    = pct_user_1b(keep_1b);

% Sort Services section descending by highest percentage
[~, sortIdx_s] = sort(max([col_s, user_s], [], 2, 'omitnan'), 'descend');
labels_s = labels_s(sortIdx_s);
col_s    = col_s(sortIdx_s);
user_s   = user_s(sortIdx_s);

% --- 2. Process 1c: Current Challenges ---
categories_col_1c = {
    'Lack of or inadequate instrumentation', ...
    'Lack of travel funds', ...
    'Lack of technical/maintenance staff', ...
    'Lack of data scientists/processors', ...
    'Data storage and management issues', ...
    'Non-reproducible data processing methods', ...
    'Hesitancy/distrust of data-sharing networks'
};

labels_col_1c = {
    'Inadequate instrumentation', ...
    'Lack of travel funds', ...
    'Too few technical staff', ...
    'Too few data scientists', ...
    'Data storage / management', ...
    'Non-reproducible processing', ...
    'Distrust of networks'
};

categories_user_1c = {
    'Long wait times for data from collaborators', ...
    'Non-standardized data across different locations/sites', ...
    'Missing metadata/fundamental site information'
};

labels_user_1c = {
    'Long waits for data', ...
    'Non-standardized data', ...
    'Missing metadata'
};

raw_col_1c  = t.WhatAreTheBiggestChallengesThatYouEncounterAsAFluxDataCollector;
raw_user_1c = t.WhatChallengesDoYouGenerallyFaceOrAnticipateAsADataUser__select;

resp_col_1c  = string(raw_col_1c(~cellfun(@isempty, raw_col_1c)));
resp_user_1c = string(raw_user_1c(~cellfun(@isempty, raw_user_1c)));

n_col_1c  = numel(resp_col_1c);
n_user_1c = numel(resp_user_1c);

pct_col_1c = zeros(numel(categories_col_1c), 1);
for k = 1:numel(categories_col_1c)
    pct_col_1c(k) = (sum(contains(resp_col_1c, categories_col_1c{k})) / n_col_1c) * 100;
end
keep_col_1c = pct_col_1c > cutoff;

pct_user_1c = zeros(numel(categories_user_1c), 1);
for k = 1:numel(categories_user_1c)
    pct_user_1c(k) = (sum(contains(resp_user_1c, categories_user_1c{k})) / n_user_1c) * 100;
end
keep_user_1c = pct_user_1c > cutoff;

% Combine Challenges into one section
labels_c = [labels_col_1c(keep_col_1c)'; labels_user_1c(keep_user_1c)'];
col_c    = [pct_col_1c(keep_col_1c);    nan(sum(keep_user_1c), 1)];
user_c   = [nan(sum(keep_col_1c), 1);   pct_user_1c(keep_user_1c)];

% Sort Challenges section descending by highest percentage
[~, sortIdx_c] = sort(max([col_c, user_c], [], 2, 'omitnan'), 'descend');
labels_c = labels_c(sortIdx_c);
col_c    = col_c(sortIdx_c);
user_c   = user_c(sortIdx_c);

% --- 3. Define Custom Y-Positions to Tighten Vertical Spacing ---
num_services = numel(labels_s);
num_chall    = numel(labels_c);

y_serv = (1:num_services)';

chall_step = 0.65;
divider_y  = num_services + 0.55;
y_chall    = divider_y + 0.45 + (0:num_chall-1)' * chall_step;

all_y       = [y_serv; y_chall];
comb_labels = [labels_s; labels_c];

% --- 4. Plot Horizontal Bar Chart ---
% fig = figure(105);
% clf(fig);
% set(fig, 'Color', 'w', 'Position', [500 500 700 440]);

ax1 = subplot(1,2,2);

% Base colors (same hues for Services & Challenges; Challenges use FaceAlpha)
col_color   = '#1E6B52'; % Deep Forest Green (Data Collectors)
user_color  = '#D96B00'; % Burnt Orange (Data Users)
chall_alpha = 0.4;      % Transparency for Challenges

%col_color   = '#005B96'; % Dark Blue (Data Collectors)
%user_color  = '#D96B00'; % Orange (Data Users)
%chall_alpha = 0.35;      % Transparency for Challenges (0 = invisible, 1 = solid)

hold on;

% Top Section: Solid grouped bars for Services
b_serv = barh(y_serv, [col_s, user_s], 'grouped', 'BarWidth', 0.9);
b_serv(1).FaceColor = col_color;
b_serv(1).EdgeColor = 'w';
b_serv(2).FaceColor = user_color;
b_serv(2).EdgeColor = 'w';

% Bottom Section: Same colors with FaceAlpha transparency for Challenges
b_chall_col = barh(y_chall, col_c, 0.50, 'FaceColor', col_color, 'FaceAlpha', chall_alpha, 'EdgeColor', 'w');
b_chall_usr = barh(y_chall, user_c, 0.50, 'FaceColor', user_color, 'FaceAlpha', chall_alpha, 'EdgeColor', 'w');

% Horizontal dashed divider between Services and Challenges
if num_services > 0 && num_chall > 0
    yline(divider_y, '--k', 'LineWidth', 1.2, 'HandleVisibility', 'off');
    
    x_center = 90; 
    
    % Use cell arrays {'Line 1', 'Line 2'} so each line's center aligns at x_center
    text(x_center, divider_y - 0.05, {'Useful', 'Services'}, ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
         'FontWeight', 'bold', 'FontSize', 14, 'Color', '#333333');
         
    text(x_center, max(all_y) + 0.40, {'Current', 'Challenges'}, ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
         'FontWeight', 'bold', 'FontSize', 14, 'Color', '#333333');
end




% % Horizontal dashed divider between Services and Challenges
% if num_services > 0 && num_chall > 0
%     yline(divider_y, '--k', 'LineWidth', 1.2, 'HandleVisibility', 'off');
% 
%     % In-plot section headers (right-aligned at x = 98)
%     text(98, divider_y - 0.05, 'Useful\newlineServices', ...
%          'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', ...
%          'FontWeight', 'bold', 'FontSize', 14, 'Color', '#333333');
% 
%     text(98, max(all_y) + 0.40, 'Current\newlineChallenges', ...
%          'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', ...
%          'FontWeight', 'bold', 'FontSize', 14, 'Color', '#333333');
% 
% end

hold off;

yticks(all_y);
yticklabels(comb_labels);
set(gca, 'YDir', 'reverse', 'YGrid', 'off', 'XGrid', 'on', 'Box', 'off');
ylim([0.45, max(all_y) + 0.45]);

% --- 5. Add Percentage Labels & "not offered to data users" ---
xOffset = 1.0;

% Labels for top Services section
for k = 1:num_services
    text(b_serv(1).YEndPoints(k) + xOffset, b_serv(1).XEndPoints(k), sprintf('%.0f%%', col_s(k)), ...
         'VerticalAlignment', 'middle', 'FontSize', 14);
     
    if user_s(k) == 0
        text(xOffset, b_serv(2).XEndPoints(k), 'not offered to data users', ...
             'VerticalAlignment', 'middle', 'FontAngle', 'italic', ...
             'Color', '#555555', 'FontSize', 14);
    else
        text(b_serv(2).YEndPoints(k) + xOffset, b_serv(2).XEndPoints(k), sprintf('%.0f%%', user_s(k)), ...
             'VerticalAlignment', 'middle', 'FontSize', 14);
    end
end

% Labels for bottom Challenges section
for k = 1:num_chall
    yPos = y_chall(k);
    if ~isnan(col_c(k))
        text(col_c(k) + xOffset, yPos, sprintf('%.0f%%', col_c(k)), ...
             'VerticalAlignment', 'middle', 'FontSize', 14);
    end
    if ~isnan(user_c(k))
        text(user_c(k) + xOffset, yPos, sprintf('%.0f%%', user_c(k)), ...
             'VerticalAlignment', 'middle', 'FontSize', 14);
    end
end

xlabel('% of survey respondents (> 2/3)', 'FontSize', 14);
title('(b) Top useful CanFlux services and current challenges', 'FontSize', 20, 'FontWeight', 'bold');
% title('(b) Top useful CanFlux services and current\newlinechallenges (> 2/3 of respondents)', 'FontSize', 20, 'FontWeight', 'bold');
ax = gca;
ax.TitleHorizontalAlignment = 'left';
ax.YAxis.FontSize = 16;
ax.YAxis.TickLength = [0 0]; 
ax.XAxis.FontSize = 14;

% --- 6. Four-Entry Legend with Sample Sizes ---
leg_handles = [b_serv(1), b_serv(2), b_chall_col, b_chall_usr];
leg_labels  = {
    sprintf('Data Collectors: Top Services (n = %d)', n_col_1b), ...
    sprintf('Data Users: Top Services (n = %d)', n_user_1b), ...
    sprintf('Data Collectors: Biggest Challenges (n = %d)', n_col_1c), ...
    sprintf('Data Users: Biggest Challenges (n = %d)', n_user_1c)
};

legend(leg_handles, leg_labels, ...
       'Location', 'southoutside', ...
       'Orientation', 'horizontal', ...
       'Color', [0.98 0.98 0.98], ...
       'EdgeColor', [0.7 0.7 0.7], ...
       'NumColumns', 2, ...
       'FontSize', 14);

xlim([0 100]);
xticks(0:20:100);

%% save figure

save_fig7 = 1;   % 0 = no, 1 = yes

if save_fig7 == 1
        filetext = 'Fig7_CFI_CanFluxSurveySummary';
        saveplotpath = fullfile(fpath, 'SiteSummary','Full_proposal_Dec2026',filetext);
        type = 'png';
        im_res = 300;
        exportgraphics(gcf, [saveplotpath '.' type], 'Resolution',im_res);
        % str_save = ['print -d' type ' -r' num2str(im_res) ' ' saveplotpath '.' type];
        % eval(str_save);
end
