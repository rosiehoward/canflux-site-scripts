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

categories_barh = {'Need for Canadian flux community','Need for own research group or institution','Overall interest in CanFlux'};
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
summaryTable = [summaryTable_necessityCanFlux, summaryTable_necessityRG(:,end), summaryTable_interest(:,end)]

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
set(fig, 'Color', 'w', 'Position', [100 100 1000 400]);
b = barh(countsMatrix', 'stacked', 'BarWidth', 0.6);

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

for k = 1:length(b)
    b(k).FaceColor = colors{k};
    b(k).EdgeColor = 'w';       % Clean white divider between segments
    b(k).LineWidth = 1.2;
end

% add labels, grid, and legend
xlabel('% of survey respondents', 'FontSize', 14); %, 'FontWeight', 'bold');
title('(a) Perceived need and interest in CanFlux', 'FontSize', 16, 'FontWeight', 'bold');

ax = gca;
ax.FontSize = 12;              % Sets X-axis tick font size
% ax.YAxis.FontSize = 15;        % Increases category label font size independently
% ax.YAxis.FontWeight = 'bold';  % Optional: makes category names bold

% add numbers to bars
% x_tips = b(end).YEndPoints;    % In barh, YEndPoints stores the horizontal tip coordinates
% y_tips = b(end).XEndPoints;    % In barh, XEndPoints stores the vertical bar positions

n_samples = cat(1,n_necessityCanFlux,n_necessityResearchGroup,n_overallInterest);

% 1. Create formatted labels from your n_samples array (e.g., n_samples =)
nLabels = compose("n = %d", n_samples);

% 2. Set fixed x-position just past 100% and match y-positions to each bar
xPos = repmat(101.5, length(n_samples), 1);
yPos = 1:length(n_samples);

% 3. Place the labels
text(xPos, yPos, nLabels, ...
     'VerticalAlignment', 'middle', ...
     'HorizontalAlignment', 'left', ...
     'FontSize', 12);

% 4. Extend x-axis slightly past 100% so labels aren't clipped, while keeping ticks at 0-100
xlim([0 112]);
xticks(0:20:100);


legend(summaryTable.Category, ...
    'Location', 'northeast', ...
    'Color', [0.98 0.98 0.98], ...
    'EdgeColor', [0.7 0.7 0.7], ...
    'FontSize', 12, ...
    'NumColumns',2);

%% 1b. (FIGURE 6b) Most useful CanFlux services.












