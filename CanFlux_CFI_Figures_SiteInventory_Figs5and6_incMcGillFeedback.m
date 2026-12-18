% CanFlux_CFI_Figures_SiteInventory_Figs5and6_v3.m
%
% Largely based on createCAFluxSiteMap.m
%
% Rosie Howard
% 18 November 2026
%
% Edited: 8 December 2026
%   - figures are now figs. 5 and 6
%   - added CSV output of stats/numbers

% Section list:
%   0. Extract data from relevant spreadsheet
%   1. Find active vs. historical vs. known
%   2a. Network (Ameriflux)
%   2b. BASE data (on Ameriflux)
%   2c. Processing (FLUXNET)
%   3. Plotting for figure 5 (CFI): Flux site with Ameriflux/FLUXNET and active/inactive info
%   4a. Plotting for figure 6 (CFI): (a) Ecosystems type and reported operating status;
%   4b. Plotting for figure 6 (CFI): (b) Data visibility and gas species coverage.
%   5. Write stats/data to columns for spreadsheet.

%% 0. Extract data from TSV file
clear;
fpath = '/Users/rosie/Documents/Micromet/CANFLUX_Database/Canadian_Flux_Sites/CanFlux';
% fname = 'AmeriFlux-sites-CanadianORIGDOWNLOAD_19August2025.tsv';    % Ameriflux data; original download
% fname_3Oct2025 = 'Canadian-Flux-Sites_DownloadedFromGoogleSheet3Oct2025_withLatLons.tsv';   % only sites with LatLons
% fname_7Oct2025 = 'Canadian-Flux-Sites_DownloadedFromGoogleSheet7Oct2025_edited.tsv';     % Ameriflux + self-reported
% fname_21Oct2025 = 'Canadian-Flux-Sites_DownloadedFromGoogleSheet21Oct2025.tsv';     % Ameriflux + self-reported
% fname_28Nov2025 = 'Canadian-Flux-Sites_DownloadedFromGoogleSheet28Nov2025.tsv';     % Ameriflux + self-reported
% fname_6Feb2026 = 'Canadian-Flux-Sites_DownloadedFromGoogleSheet6Feb2026.tsv';     % Ameriflux + self-reported
% fname_10Feb2026 = 'Canadian-Flux-Sites_DownloadedFromGoogleSheet10Feb2026_NotIncludingProposedSites.tsv';   % Ameriflux + self-reported (not including proposed sites) -> presented on Can-Peat 2026 poster
% fname_20Feb2026 = 'Canadian-Flux-Sites_DownloadedFromGoogleSheet20Feb2026_NotIncludingProposedSites.tsv';   % Ameriflux + self-reported (not including proposed sites) -> for CFI proposal

fname_UseForCFI = 'Canadian-Flux-Sites_DownloadedFromGoogleSheet8Dec2026_UseForCFIProposal_NotIncludingProposedSites.tsv';

% fname_18Nov2026 = 'Canadian-Flux-Sites_DownloadedFromGoogleSheet18Nov2026_NotIncludingProposedSites.tsv';   % Ameriflux + self-reported (not including proposed sites) -> for CFI proposal
w = warning('off', 'MATLAB:table:ModifiedAndSavedVarnames');
t = readtable(fullfile(fpath,fname_UseForCFI), "FileType","text",'Delimiter', '\t');                    % does not include proposed towers

fname_ORIG_17Sept2025 = 'Canadian-Flux-Sites_17Sept2025_ORIG_forComparison.tsv';
v = readtable(fullfile(fpath,fname_ORIG_17Sept2025), "FileType","text",'Delimiter', '\t');

fname_incProposedSites_UseForCFI = 'Canadian-Flux-Sites_DownloadedFromGoogleSheet8Dec2026_UseForCFIProposal_IncludingProposedSites.tsv';
x = readtable(fullfile(fpath,fname_incProposedSites_UseForCFI), "FileType","text",'Delimiter', '\t');   % includes proposed towers

% fname_Baldocchi = 'CanadianSites_Baldocchi2025.csv';
% t = readtable(fullfile(fpath,fname_Baldocchi),'Delimiter', ',');

addpath(genpath(fpath));


%% 1. Find active vs. historical vs. unknown 

activeSitesCol = t.ActiveSite;

% find sites that have not recorded active/inactive
activeUnknown = isnan(activeSitesCol);
n_activeUnknown = sum(activeUnknown) - 2;    % subtract 2 for the subheaders in column 1 (siteID)
ind_activeUnknown = find(activeUnknown);     % includes indices for rows with subheaders in column 1 (siteID)
ind = find(strcmp(t.AmerifluxSiteID,'Sites likely not registered on Ameriflux'));   % identify index dividing Ameriflux and non-Ameriflux sites in spreadsheet
ind_remove = ind_activeUnknown == ind;
ind_activeUnknown(ind_remove) = [];
ind_activeUnknown(1) = [];

ind_activeSites = find(activeSitesCol > 0);
n_activeSites = length(ind_activeSites);

ind_inactiveSites = find(activeSitesCol == 0);
n_inactiveSites = length(ind_inactiveSites);

ind_nocoords = find(isnan(t.Latitude_degrees_));
% ind_nocoords = find(isnan(t.Latitude_degrees_));

% find active sites with coords
ind_activeSites_WithCoords = setdiff(ind_activeSites, ind_nocoords, 'stable');
n_activeSites_WithCoords = length(ind_activeSites_WithCoords);

% find inactive sites with coords
ind_inactiveSites_WithCoords = setdiff(ind_inactiveSites, ind_nocoords, 'stable');
n_inactiveSites_WithCoords = length(ind_inactiveSites_WithCoords);

% find sites with active/inactive not recorded with coords
ind_activeUnknown_WithCoords = setdiff(ind_activeUnknown, ind_nocoords, 'stable');
n_activeUnknown_WithCoords = length(ind_activeUnknown_WithCoords);

% remove site listings if lat/lon doesn't exist (for all categories)
% common_values = intersect(ind_activeSites,ind_nocoords);
% for i = 1:length(common_values)
%     mask = (ind_activeSites ~= common_values(i));
%     ind_activeSites = ind_activeSites(mask);
% end

% % remove site listings if lat/lon doesn't exist (for all categories)
% common_values = intersect(ind_inactiveSites,ind_nocoords);
% for i = 1:length(common_values)
%     mask = (ind_inactiveSites ~= common_values(i));
%     ind_inactiveSites = ind_inactiveSites(mask);
% end
% n_inactiveSites_WithCoords = length(ind_inactiveSites);

% remove site listings if lat/lon doesn't exist (for all categories)
% common_values = intersect(ind_activeUnknown,ind_nocoords);
% for i = 1:length(common_values)
%     mask = (ind_activeUnknown ~= common_values(i));
%     ind_activeUnknown = ind_activeUnknown(mask);
% end
% n_activeUnknown_WithCoords = length(ind_activeUnknown);


%% 2. Network, processing, and data (registered on Ameriflux/FLUXNET-processed/has data on Ameriflux)

% 2a. Ameriflux
[a,b] = size(t);
ind_divide = find(strcmp(t.AmerifluxSiteID,'Sites likely not registered on Ameriflux'));   % identify index dividing Ameriflux and non-Ameriflux sites in spreadsheet

ind_Ameriflux = 2:ind_divide-1;    % start at second index, until one before the dividing subheader
ind_nonAmeriflux = ind_divide+1:a;

n_Ameriflux = length(ind_Ameriflux);
n_nonAmeriflux = length(ind_nonAmeriflux);
% check
n_totalSites = n_Ameriflux + n_nonAmeriflux;
n_totalSites_withCoords = n_totalSites - (length(ind_nocoords) - 2);   % subtract extra 2 for header rows

ind_Ameriflux_WithCoords = find(~isnan(t.Latitude_degrees_(1:ind_divide-1)));   % same as ind_Ameriflux
ind_nonAmeriflux_WithCoords = find(~isnan(t.Latitude_degrees_(ind_divide+1:a)));

n_Ameriflux_WithCoords = length(find(~isnan(t.Latitude_degrees_(1:ind_divide-1))));
n_nonAmeriflux_WithCoords = length(find(~isnan(t.Latitude_degrees_(ind_divide+1:a))));
% check
% n_totalSites_WithCoords = n_Ameriflux_WithCoords + n_nonAmeriflux_WithCoords;

%% 2b. On Ameriflux AND BASE data

% these should all have coords since they will be on Ameriflux by definition
% sites with data
ind_Ameriflux_BASE = find(~isnan(t.AmeriFluxBASEDataStart));
n_Ameriflux_BASE = length(ind_Ameriflux_BASE);

ind_Ameriflux_noBASE = find(isnan(t.AmeriFluxBASEDataStart(1:ind_divide)));
n_Ameriflux_noBASE = length(ind_Ameriflux_noBASE) - 2;  % subtract 2 for NaNs (subheader rows)
% check
n_BASE_noBASE = n_Ameriflux_BASE + n_Ameriflux_noBASE;

% also want data availability for all sites
ind_noDataAny = find(isnan(t.AmeriFluxBASEDataStart));
ind_remove_subheaders = find(ind_noDataAny == ind_divide);
ind_noDataAny(ind_remove_subheaders) = [];
ind_noDataAny(1) = [];

%% 2c. FLUXNET

% these should all have coords since they will be on Ameriflux by
% definition, and also all be a subset of the BASE data indices
ind_Ameriflux_Fluxnet = find(~isnan(t.AmeriFluxFLUXNETDataStart));
n_Ameriflux_Fluxnet = length(ind_Ameriflux_Fluxnet);

ind_Ameriflux_noFluxnet = find(isnan(t.AmeriFluxFLUXNETDataStart(1:ind_divide)));
n_Ameriflux_noFluxnet = length(ind_Ameriflux_noFluxnet) - 2;  % subtract 2 for NaNs (subheader rows)
% check
n_Fluxnet_noFluxnet = n_Ameriflux_Fluxnet + n_Ameriflux_noFluxnet;

%% Details for map - site owners

%******************
% This section is just a starting point, may need manual input as some PIs
% are included in PI "groups" of towers but are not directly named/on the
% master contact list...
%******************

% can use loaded table column Principal_Investigator_ instead to link to
% the sites/coords for mapping

% 1. Read the CSV file as strings (adjust filename as needed)
filename = fullfile(fpath,'SiteSummary','Full_proposal_Dec2026','SiteOwners_CFI_Interest_OptIn.csv'); 
opts = detectImportOptions(filename, 'TextType', 'string');
opts.DataLines = [6, Inf]; % Skip the top 5 header/metadata rows
T = readtable(filename, opts);

% Extract Column A and Column D
CFI_contacts = rmmissing(T{:, 1});  % contacts from master contact sheet
CFI_PIs = rmmissing(T{:, 3});       % PIs who are part of the proposal
% CFI_allSites_PIs = rmmissing(T{:, 4});        % read from site inventory instead (next line)
CFI_allSites_PIs = t.PrincipalInvestigator__emailAddress_;

% Remove section headers from Column A
headers = ["NAMED IN PROPOSAL", "POTENTIAL OTHER COLLABORATORS", ...
           "SURVEY RESPONDENTS NOT ALREADY CONFIRMED", "CANFLUX PIs (TEAM LEADERS)"];
CFI_contacts = CFI_contacts(~ismember(upper(strtrim(CFI_contacts)), headers));

% 2. Clean contact list names and generate normalized "First Last" keys
CFI_contacts_clean = arrayfun(@cleanName, CFI_contacts);
CFI_contacts_clean = CFI_contacts_clean(CFI_contacts_clean ~= "");
CFI_contacts_keys  = arrayfun(@getFirstLastKey, CFI_contacts_clean);

% 3. Parse CFI_allSites_PIs (split multiple PIs per cell and clean them)
raw_allSites_list = strings(0, 1);
row_idx_tracker   = zeros(0, 1); 

for i = 1:length(CFI_allSites_PIs)
    entry = CFI_allSites_PIs(i);
    if ismissing(entry) || strtrim(string(entry)) == ""           % <--- ADD (safeguard for empty/missing rows)
        continue;                                                 % <--- ADD
    end  

    % Remove bracketed notes e.g. "[was Charles Bourque...]"
    entry = regexprep(entry, '\[.*?\]', '');
    % Remove parenthetical emails/notes e.g. "(sara.knox@mcgill.ca)"
    entry = regexprep(entry, '\(.*?\)', '');
    % Remove standalone email addresses e.g. "Andy Black andrew.black@ubc.ca"
    entry = regexprep(entry, '\S+@\S+', '');
    % Remove "and" between names (e.g. "Andreas Christen and Timothy Oke")
    entry = regexprep(entry, '\s+and\s+', ', ');
    
    % Split by comma or semicolon for cells containing multiple PIs
    parts = split(entry, [",", ";"]);
    raw_allSites_list = [raw_allSites_list; parts]; %#ok<AGROW>
    row_idx_tracker   = [row_idx_tracker; repmat(i, numel(parts), 1)];
end

% Clean each extracted name from site inventory
CFI_allSites_PIs_clean = arrayfun(@cleanName, raw_allSites_list);
valid_mask             = CFI_allSites_PIs_clean ~= "";            
CFI_allSites_PIs_clean = CFI_allSites_PIs_clean(valid_mask);     
row_idx_tracker        = row_idx_tracker(valid_mask);  

% 4. Deduplicate CFI_allSites_PIs based on normalized "First Last" keys
CFI_allSites_PIs_keys = arrayfun(@getFirstLastKey, CFI_allSites_PIs_clean);
CFI_PI_keys  = arrayfun(@getFirstLastKey, CFI_PIs);

% find indices where names in contact list have sites in site PI list (i.e. in table t)
all_matches_contacts_mask   = ismember(CFI_allSites_PIs_keys, CFI_contacts_keys);
ind_InContactList = unique(row_idx_tracker(all_matches_contacts_mask));         
n_InContactList = length(ind_InContactList);

% CATEGORY (1) on plot: sites receiving CFI equipment AND new towers
ind_CFI_equipment = find(t.ReceivingCFIEquipment > 0);
n_CFI_equipment = length(ind_CFI_equipment);

% use spreadsheet "x" including proposed sites to add new tower locations
ind_divide_proposed = find(strcmp(x.AmerifluxSiteID,'Proposed sites'));   % identify index dividing Ameriflux and non-Ameriflux sites in spreadsheet
[c,d] = size(x);
ind_newTowers = ind_divide_proposed+1:c;
% remove David Olefeldt's proposed tower (he is not included in the proposal)
ind_David = find(strcmp(x.PrincipalInvestigator__emailAddress_(ind_newTowers),'David Olefeldt (olefeldt@ualberta.ca)'));
ind_newTowers(7) = [];
n_newTowers = length(ind_newTowers);
ind_CFI_equipment_newTowers = union(ind_CFI_equipment,ind_newTowers);

% ind_CFI_equipment_newTowers = setdiff(ind_CFI_equipment_newTowers,ind_newTowers);
n_CFI_equipment_newTowers = length(ind_CFI_equipment_newTowers);




% CATEGORY (2) on plot: sites owned by CFI PI partners NOT requesting new
% equipment
% find indices where CFI PI names have sites in site PI list (i.e. in table t)
all_matches_CFIPIs_mask   = ismember(CFI_allSites_PIs_keys, CFI_PI_keys);
ind_sitePI_CFI_PI = unique(row_idx_tracker(all_matches_CFIPIs_mask));
n_sitePI_CFI_PI = length(ind_sitePI_CFI_PI);
% find indices where CFI PI sites have coords
ind_sitePI_CFI_PI_withCoords = setdiff(ind_sitePI_CFI_PI,ind_nocoords,'stable');
n_sitePI_CFI_PI_withCoords = length(ind_sitePI_CFI_PI_withCoords);
% remove sites already in category (1)
ind_sitePI_CFI_PI_withCoords_noNewEquip = setdiff(ind_sitePI_CFI_PI_withCoords,ind_CFI_equipment,'stable');
n_sitePI_CFI_PI_withCoords_noNewEquip = length(ind_sitePI_CFI_PI_withCoords_noNewEquip);

% % CATEGORY (2) on plot: sites owned by CFI PI partners
% % find indices where CFI PI names have sites in site PI list (i.e. in table t)
% all_matches_CFIPIs_mask   = ismember(CFI_allSites_PIs_keys, CFI_PI_keys);
% ind_sitePI_CFI_PI = unique(row_idx_tracker(all_matches_CFIPIs_mask));
% n_sitePI_CFI_PI = length(ind_sitePI_CFI_PI);
% % find indices where CFI PI sites have coords
% ind_sitePI_CFI_PI_withCoords = setdiff(ind_sitePI_CFI_PI,ind_nocoords,'stable');
% n_sitePI_CFI_PI_withCoords = length(ind_sitePI_CFI_PI_withCoords);

% CATEGORY (3) on plot: PIs with site in contact list only, not CFI PI
ind_contactOnly_NoCFI = setdiff(ind_InContactList, ind_sitePI_CFI_PI);
n_contactOnly_NoCFI = length(ind_contactOnly_NoCFI);
% find indices where site PIs also in contact list (not CFI PI) have sites WITH coords
ind_contactOnly_NoCFI_withCoords = setdiff(ind_contactOnly_NoCFI, ind_nocoords, 'stable');
n_contactOnly_NoCFI_withCoords = length(ind_contactOnly_NoCFI_withCoords);

all_t_rows = (1:height(t))';
ind_divide = find(strcmp(t.AmerifluxSiteID,'Sites likely not registered on Ameriflux'));   % identify index dividing Ameriflux and non-Ameriflux sites in spreadsheet
% next two lines remove the rows with subheaders
all_t_rows(ind_divide) = [];
all_t_rows(1) = [];

% Inverse of ind_sitePI_InContactList (rows in 't' with NO contact list PI)
ind_NotContact = setdiff(all_t_rows, ind_InContactList,'stable');
n_NotContact = length(ind_NotContact);
% Inverse of ind_sitePI_CFI_PI (rows in 't' with NO CFI PI)
ind_NOT_CFI_PI = setdiff(all_t_rows, ind_sitePI_CFI_PI,'stable');
n_NOT_CFI_PI = length(ind_NOT_CFI_PI);

% find indices where site PI is NOT in contact list AND not CFI PI where sites have coords
ind_NotContact_NotCFI = intersect(ind_NotContact,ind_NOT_CFI_PI);
n_NotContact_NotCFI = length(ind_NotContact_NotCFI);
ind_NotContact_NotCFI_withCoords = setdiff(ind_NotContact_NotCFI,ind_nocoords);
n_NotContact_NotCFI_withCoords = length(ind_NotContact_NotCFI_withCoords);

% CATEGORY (4) on plot: site PIs not in contact list or CFI PI, and sites have BASE data
% subset of indices with PI not in contact list, no CFI PI, but sites have BASE data
ind_NotContact_NotCFI_withCoords_withBASEdata = intersect(ind_NotContact_NotCFI_withCoords,ind_Ameriflux_BASE);
n_NotContact_NotCFI_withCoords_withBASEdata = length(ind_NotContact_NotCFI_withCoords_withBASEdata);

% CATEGORY (5) on plot: site PIs not in contact list or CFI PI, and sites have NO BASE data
ind_NotContact_NotCFI_withCoords_noBASEdata = intersect(ind_NotContact_NotCFI_withCoords,ind_noDataAny);
n_NotContact_NotCFI_withCoords_noBASEdata = length(ind_NotContact_NotCFI_withCoords_noBASEdata);
% ind_NotContact_NotCFI_withCoords_noBASEdata = intersect(ind_NotContact_NotCFI_withCoords,ind_Ameriflux_noBASE);
% n_NotContact_NotCFI_withCoords_noBASEdata = length(ind_NotContact_NotCFI_withCoords_noBASEdata);
% only one site that is ALSO on Ameriflux, and we don't know if it's active or not 
% (Elisa Fleischer, email address not working) decided this site is INactive (very unlikely it still is)


% find the unique names in the site inventory PI list
[uniqueD_keys, uniqueIdx] = unique(CFI_allSites_PIs_keys, 'stable');
uniqueD_names = CFI_allSites_PIs_clean(uniqueIdx);      

% 5. Compare CFI_allSites_PIs (4th column) against contact list (first column in
% spreadsheet)
isMatch = ismember(uniqueD_keys, CFI_contacts_keys);

matched_PIs   = sort(uniqueD_names(isMatch));   % site PIs interested in CanFlux
n_matched_PIs = length(matched_PIs);
unmatched_PIs = sort(uniqueD_names(~isMatch));  % site PIs who have not shown interest (yet)
n_unmatched_PIs = length(unmatched_PIs);

% 6. Display the results
fprintf('=== IN CONTACT LIST (%d) ===\n', length(matched_PIs));
disp(matched_PIs);

fprintf('=== NOT IN CONTACT LIST (%d) ===\n', length(unmatched_PIs));
disp(unmatched_PIs);

% 7. Do the same for CFI_PIs (3rd column) against contact list (first column in
% spreadsheet)
% CFI_PI_keys  = arrayfun(@getFirstLastKey, CFI_PIs);

isMatch_CFI_PI = ismember(uniqueD_keys, CFI_PI_keys);

matched_CFI_PIs   = sort(uniqueD_names(isMatch_CFI_PI));   % site PIs part of CFI proposal
n_matched_CFI_PIs = length(matched_CFI_PIs);
unmatched_CFI_PIs = sort(uniqueD_names(~isMatch_CFI_PI));  % site PIs not part of proposal
n_unmatched_CFI_PIs = length(unmatched_CFI_PIs);

% 8. Display the results
% fprintf('=== CFI partners with sites (%d) ===\n', length(matched_CFI_PIs));
% disp(matched_CFI_PIs);

% fprintf('=== CFI partners without sites (%d) ===\n', length(unmatched_CFI_PIs));
% disp(unmatched_CFI_PIs);

%% Helper Functions
function out = cleanName(str)
    str = strtrim(str);
    % Remove common prefixes/suffixes like "Dr.", "Dr", ", Dr"
    str = regexprep(str, '(?i)\bdr\.?\b', '');
    str = regexprep(str, ',', '');
    % Collapse multiple spaces into a single space
    out = strtrim(regexprep(str, '\s+', ' '));
end

function key = getFirstLastKey(name)
    % Lowercase and remove periods/hyphens/accents for flexible matching
    cleanStr = lower(name);
    cleanStr = replace(cleanStr, ["."], "");
    
    % Handle nicknames in parentheses if any remained, e.g., "T. Andrew (Andy) Black"
    cleanStr = regexprep(cleanStr, '\(.*?\)', '');
    cleanStr = strtrim(regexprep(cleanStr, '\s+', ' '));
    
    tokens = split(cleanStr, ' ');
    if length(tokens) >= 2
        % Combine first word and last word (ignores middle names/initials)
        key = tokens(1) + " " + tokens(end);
    else
        key = cleanStr;
    end
end


%% PLOTTING BEGINS HERE

%% 3. FIGURE 4: Canadian map of flux sites

% FIRST, run sections 1 and 2

% Automatically download Natural Earth national boundaries (only runs
% once) - DONE
shpFile = 'ne_50m_admin_0_countries.shp';
outputFolder = fullfile(fpath,'map_data');
% if ~isfile(fullfile(outputFolder,shpFile))
%     disp('Downloading Natural Earth country boundaries...');
%     url = 'https://naciscdn.org';
%     zipFile = 'ne_countries.zip';
%     websave(zipFile, url);
%     unzip(zipFile,outputFolder);
%     delete(zipFile);
% end

% define some colours
% RGB = [173 216 230]/256;
RGB_lightblue = [235 256 256]/256;
RGB_lightgrey = [240 240 240]/256;
RGB_midgrey = [225 225 225]/256;
RGB_grey = [211 211 211]/256;
RGB_darkgrey = [71 71 71]/256;

blue = [57 106 177]./255;
red = [204 37 41]./255;
black = [83 81 84]./255;
green = [62 150 81]./255;
brown = [146 36 40]./255;
purple = [107 76 154]./255;
cl_colors = {blue, red, black, ...
             green, brown, purple};
cl_str_clr_names = ["blue", "red", "black", "green", "brown", "purple"];

RGB = orderedcolors("gem");
H = rgb2hex(RGB);

% set up figure and Lambert Conformal Conic projection (R2024a)
% close all;
fig = figure(100);
clf(fig);
set(fig, 'Color', 'w', 'Position', [100 100 800 850]);
ax = axesm('lambert', ...
    'MapLatLimit', [41 81], ...
    'MapLonLimit', [-150 -40], ...
    'Origin', [0 -90 0], ...
    'Frame', 'off', ...
    'Grid', 'off', ...
    'MeridianLabel', 'off', ...
    'ParallelLabel', 'off', ...
    'GColor', [0.8 0.8 0.8], ...
    'GLineStyle', ':');

% WITH GRID
% ax = axesm('lambert', ...
%     'MapLatLimit', [41 81], ...
%     'MapLonLimit', [-142 -52], ...
%     'Origin', [0 -90 0], ...
%     'Frame', 'on', ...
%     'FLineWidth',2,...
%     'Grid', 'on', ...
%     'MeridianLabel', 'on', ...
%     'ParallelLabel', 'on', ...
%     'MLabelParallel', 'south', ...
%     'PLabelMeridian', 'east', ...
%     'GColor', [0.8 0.8 0.8], ...
%     'GLineStyle', ':');

% ax = axesm('lambert', ...
%     'MapLatLimit', [41 81], ...
%     'MapLonLimit', [-142 -52], ...
%     'Origin', [0 -90 0], ...
%     'FLatLimit', [], ...              % Removes curved wedge frame
%     'FLonLimit', [], ... 
%     'Frame', 'on', ...
%     'FLineWidth',2,...
%     'Grid', 'on', ...
%     'MeridianLabel', 'on', ...
%     'ParallelLabel', 'on', ...
%     'MLabelParallel', 'south', ...
%     'PLabelMeridian', 'east', ...
%     'GColor', [0.8 0.8 0.8], ...
%     'GLineStyle', ':');
% hold on;

% 3. Load and plot national boundaries
% shpFile = 'ne_50m_admin_0_countries.shp';
try 
    % Read shapefile into a R2024a geospatial table
    shpPath = fullfile(outputFolder, shpFile);
    countries = readgeotable(shpPath);
    
    % Plot neighbouring countries (use geoshow for axesm maps)
    geoshow(ax, countries, 'FaceColor', RGB_lightgrey, 'EdgeColor', 'none', 'LineWidth', 0.5);
    % geoshow(ax, countries, 'FaceColor', [0.93 0.93 0.91], 'EdgeColor', [0.55 0.55 0.55], 'LineWidth', 0.5);
    
    % Highlight Canada specifically
    canada = countries(strcmp(countries.ADMIN, 'Canada'), :);
     geoshow(ax, canada, 'FaceColor', RGB_midgrey, 'EdgeColor', 'none'); 
    % geoshow(ax, canada, 'FaceColor', RGB_midgrey, 'EdgeColor', [0.35 0.35 0.35], 'LineWidth', 0.8);
    % geoshow(ax, canada, 'FaceColor', [0.85 0.91 0.86], 'EdgeColor', [0.2 0.2 0.2], 'LineWidth', 1);

    % Add Canadian province boundaries                                                      
    provShpPath = fullfile(outputFolder, 'natural_earth_vector','50m_cultural','ne_50m_admin_1_states_provinces.shp');            
    admin1 = readgeotable(provShpPath);                                                     
    if ismember('admin', admin1.Properties.VariableNames)                                  
        caProvinces = admin1(strcmp(admin1.admin, 'Canada'), :);                            
    else                                                                                   
        caProvinces = admin1(strcmp(admin1.ADMIN, 'Canada'), :);                            
    end                                                         

    geoshow(ax, caProvinces, 'FaceColor', 'none', 'EdgeColor', [0.65 0.65 0.65], 'LineWidth', 0.5); % <--- CHANGED (lightened grey from 0.45 to 0.65)
    geoshow(ax, canada, 'FaceColor', 'none', 'EdgeColor', [0.35 0.35 0.35], 'LineWidth', 0.8);      % <--- ADDED (draws darker national outline on top)
    % geoshow(ax, caProvinces, 'FaceColor', 'none', 'EdgeColor', [0.45 0.45 0.45], 'LineWidth', 0.5); 

catch ME
    % Display the actual error message so you can see what failed
    warning('Shapefile failed to load: %s', ME.message);
    
    % Offline fallback using geoshow
    land = readgeotable('landareas.shp');
    usa = readgeotable('usastatehi.shp');
    geoshow(ax, land, 'FaceColor', [0.85 0.91 0.86], 'EdgeColor', [0.2 0.2 0.2], 'LineWidth', 1.1);
    geoshow(ax, usa, 'FaceColor', [0.93 0.93 0.91], 'EdgeColor', [0.55 0.55 0.55], 'LineWidth', 0.8);
end

%------------------------------------------------------------------------
% plotting for CFI proposal
%------------------------------------------------------------------------

% Plot:
%   (1) Existing sites with proposed equipment (all active)
%   (2) CFI PI-owned sites (active/inactive)
%   (3) Interest shown in CanFlux (contact list) + NOT CFI PI (active/inactive)
%   (4) No interest shown (not in contact list) + data available (active OR inactive/status unknown)
%   (5) No interest shown (not in contact list) + NO data currently available (active/inactive)

% ONE inactive site that is owned by non-contact, non-CFI, with no BASE data (Elisa Fleischer, index 44, 16 Dec 2026)
% NO ACTIVE sites in "not contact" + "not CFI PI" with BASE data (or rather some are unknown status)


% Category (5a): "Remaining" sites owned by PIs who have NOT shown interest + inactive + no BASE data
common_inds10 = intersect(ind_NotContact_NotCFI_withCoords_noBASEdata,ind_inactiveSites_WithCoords);
% common_inds8 = intersect(ind_sitePI_NOT_InContactList,ind_inactiveSites_WithCoords);
h10 = plotm(t.Latitude_degrees_(common_inds10),t.Longitude_degrees_(common_inds10),'v','MarkerSize',6,...
    'MarkerEdgeColor',black,'MarkerFaceColor','white','LineWidth',1);
hold on;

% Category (5b): "Remaining" sites owned by PIs who have NOT shown interest + active +
% no BASE data -- NONE, these are all inactive (common_inds10)
common_inds9 = intersect(ind_NotContact_NotCFI_withCoords_noBASEdata,ind_activeSites_WithCoords);
% % common_inds8 = intersect(ind_sitePI_NOT_InContactList,ind_inactiveSites_WithCoords);
% h9 = plotm(t.Latitude_degrees_(common_inds9),t.Longitude_degrees_(common_inds9),'v','MarkerSize',6,...
%     'MarkerEdgeColor',black,'MarkerFaceColor',black,'LineWidth',1);
n_cat5 = length(common_inds10) + length(common_inds9);

% Category (4a): Sites owned by PIs who have NOT shown interest + inactive + status unknown + WITH BASE data
% 15 sites, 4 of which were NOT part of Fluxnet-Canada (CF1, MA1, MA2, MA3)
ind_inactiveAndStatusUnknown_withCoords = union(ind_inactiveSites_WithCoords,ind_activeUnknown_WithCoords);
common_inds8 = intersect(ind_NotContact_NotCFI_withCoords_withBASEdata,ind_inactiveAndStatusUnknown_withCoords);
h8 = plotm(t.Latitude_degrees_(common_inds8),t.Longitude_degrees_(common_inds8),'v','MarkerSize',6,...
    'MarkerEdgeColor',red,'MarkerFaceColor','white','LineWidth',1);
n_cat4 = length(common_inds8);

% Category (4): Sites owned by PIs who have NOT shown interest + active -->
% ZERO in this category (some are unknown if active or not)
% common_inds7 = intersect(ind_NotContact_NotCFI_withCoords_withBASEdata,ind_activeSites_WithCoords);
% h7 = plotm(t.Latitude_degrees_(common_inds7),t.Longitude_degrees_(common_inds7),'v','MarkerSize',6,...
%     'MarkerEdgeColor',red,'MarkerFaceColor',black,'LineWidth',0.8);

% Category (3a): Sites owned by PIs who HAVE shown interest + inactive + status unknown
common_inds6 = intersect(ind_contactOnly_NoCFI,ind_inactiveAndStatusUnknown_withCoords);
% common_inds6 = intersect(ind_contactOnly_NoCFI,ind_inactiveSites_WithCoords);
% common_inds6 = intersect(ind_sitePI_InContactList,ind_inactiveSites);
h6 = plotm(t.Latitude_degrees_(common_inds6),t.Longitude_degrees_(common_inds6),'o','MarkerSize',9,...
    'MarkerEdgeColor',blue,'MarkerFaceColor','white','LineWidth',2.5);

% Category (3b): Sites owned by PIs who HAVE shown interest + active
common_inds5 = intersect(ind_contactOnly_NoCFI,ind_activeSites_WithCoords);
% common_inds5 = intersect(ind_sitePI_InContactList,ind_activeSites);
h5 = plotm(t.Latitude_degrees_(common_inds5),t.Longitude_degrees_(common_inds5),'o','MarkerSize',9,...
    'MarkerEdgeColor',black,'MarkerFaceColor',blue,'LineWidth',0.8);
n_cat3 = length(common_inds6) + length(common_inds5);

% Category (2a): Sites owned by CFI PIs (proposal partners) + inactive
common_inds4 = intersect(ind_sitePI_CFI_PI_withCoords_noNewEquip,ind_inactiveSites_WithCoords);
h4 = plotm(t.Latitude_degrees_(common_inds4),t.Longitude_degrees_(common_inds4),'square','MarkerSize',9,...
    'MarkerEdgeColor',green,'MarkerFaceColor','white','LineWidth',2);

% Category (2b): Sites owned by CFI PIs (proposal partners) + active
common_inds3 = intersect(ind_sitePI_CFI_PI_withCoords_noNewEquip,ind_activeSites_WithCoords);
h3 = plotm(t.Latitude_degrees_(common_inds3),t.Longitude_degrees_(common_inds3),'square','MarkerSize',9,...
    'MarkerEdgeColor',black,'MarkerFaceColor',green,'LineWidth',0.8);
n_cat2 = length(common_inds4) + length(common_inds3);

% % Category (2a): Sites owned by CFI PIs (proposal partners) + inactive
% common_inds4 = intersect(ind_sitePI_CFI_PI,ind_inactiveSites_WithCoords);
% h4 = plotm(t.Latitude_degrees_(common_inds4),t.Longitude_degrees_(common_inds4),'square','MarkerSize',9.5,...
%     'MarkerEdgeColor',green,'MarkerFaceColor','white','LineWidth',2);
% 
% % Category (2b): Sites owned by CFI PIs (proposal partners) + active
% common_inds3 = intersect(ind_sitePI_CFI_PI,ind_activeSites_WithCoords);
% h3 = plotm(t.Latitude_degrees_(common_inds3),t.Longitude_degrees_(common_inds3),'square','MarkerSize',9.5,...
%     'MarkerEdgeColor',black,'MarkerFaceColor',green,'LineWidth',0.8);
% n_cat2 = length(common_inds4) + length(common_inds3);

% (7) Sites receiving proposed CFI equipment + inactive (NONE!)
% common_inds2 = intersect(ind_CFI_equipment,ind_inactiveSites);
% h2 = plotm(t.Latitude_degrees_(common_inds2),t.Longitude_degrees_(common_inds2),'^','MarkerSize',8,...
%     'MarkerEdgeColor','#FF8800','MarkerFaceColor','white','LineWidth',2);

% Category (1a): Sites receiving proposed CFI equipment + active
common_inds2 = intersect(ind_CFI_equipment,ind_activeSites);
h2 = plotm(t.Latitude_degrees_(common_inds2),t.Longitude_degrees_(common_inds2),'^','MarkerSize',9.5,...
    'MarkerEdgeColor',black,'MarkerFaceColor','#FF8800','LineWidth',0.8);

% Category (1b): Sites receiving proposed CFI equipment + inactive
common_inds1a = intersect(ind_CFI_equipment,ind_inactiveSites);
h1a = plotm(t.Latitude_degrees_(common_inds1a),t.Longitude_degrees_(common_inds1a),'^','MarkerSize',9.5,...
    'MarkerEdgeColor',black,'MarkerFaceColor','#FF8800','LineWidth',2);
    % 'MarkerEdgeColor','#FF8800','MarkerFaceColor','white','LineWidth',2);
n_cat1 = length(common_inds1a) + length(common_inds2);

% Category (1c): proposed new towers (also part of "receiving CFI equipment")
common_inds1b = ind_newTowers;
h1b = plotm(x.Latitude_degrees_(common_inds1b),x.Longitude_degrees_(common_inds1b),'^','MarkerSize',9.5,...
    'MarkerEdgeColor',black,'MarkerFaceColor','#FF8800','LineWidth',0.8);
n_cat1b = length(common_inds1b);

% legend and labels
set(h1a,'linestyle','none')
% set(h2,'linestyle','none')
set(h3,'linestyle','none')
set(h4,'linestyle','none')
set(h5,'linestyle','none')
set(h6,'linestyle','none')
% set(h7,'linestyle','none')
set(h8,'linestyle','none')
set(h10,'linestyle','none')

legend([h1b h3 h5 h8 h10 h4],{['CFI-PI owned sites requesting new equipment (' ...
    num2str(n_cat1) ') or full EC towers (' num2str(n_cat1b) ')'],...
    ['Other existing CFI-PI owned sites (' num2str(n_cat2) ')'],...
    ['Sites with PI-demonstrated interest in CanFlux (' num2str(n_cat3) ')'],...
    ['Other historical sites with data available (' num2str(n_cat4) ')'],...
    ['Remaining sites (' num2str(n_cat5) ')'],...
    '(All hollow markers = inactive or status unknown)'},...
    'FontSize',14,'Location','northeast',...
    'Color', [1 1 1 0.85], ...   % Soft off-white background
    'EdgeColor', [0.4 0.4 0.4], ...   % Crisp border line
    'TextColor', [0.1 0.1 0.1])   % Dark grey text)

% legend([h1 h3 h5 h8 h9 h10],{['Existing sites with proposed new equipment (' num2str(n_cat1) ')'],...
%     ['Proposal partner-PI owned (' num2str(n_cat2) ')'],...
%     ['Sites with PI-demonstrated interest in CanFlux (' num2str(n_cat3) ')'],...
%     ['Other historical sites with data available (' num2str(n_cat4) ')'],...
%     ['Remaining sites (' num2str(n_cat5) ')'],...
%     'Hollow markers = inactive or status unknown'},...
%     'FontSize',14,'Location','northeast',...
%     'Color', [1 1 1 0.85], ...   % Soft off-white background
%     'EdgeColor', [0.4 0.4 0.4], ...   % Crisp border line
%     'TextColor', [0.1 0.1 0.1])   % Dark grey text)

n_total_WithCoords = n_Ameriflux_WithCoords + n_nonAmeriflux_WithCoords;
n_total_withCoords_plusNewTowers = n_totalSites_withCoords + n_newTowers;
str1 = sprintf('%d total sites in proposed CanFlux network', n_total_withCoords_plusNewTowers);
str2 = sprintf('%d existing sites with known coordinates', n_total_WithCoords);

% Place in the bottom-left corner of the map frame
text(0.58, 0.72, str1, ...
    'Units', 'normalized', ...
    'FontSize', 12, ...
    'FontWeight', 'bold', ...
    'Color', [0.15 0.15 0.15], ...
    'EdgeColor', 'none', ...
    'Margin', 6);
text(0.60, 0.69, str2, ...
    'Units', 'normalized', ...
    'FontSize', 12, ...
    'FontWeight', 'bold', ...
    'Color', [0.15 0.15 0.15], ...
    'EdgeColor', 'none', ...
    'Margin', 6);
% % for plot with lat lon grid
% text(0.03, 0.79, str, ...
%     'Units', 'normalized', ...
%     'FontSize', 11, ...
%     'FontWeight', 'bold', ...
%     'Color', [0.15 0.15 0.15], ...
%     'EdgeColor', 'none', ...
%     'Margin', 6);
    % 'BackgroundColor', [1 1 1 0.85], ... % Semi-transparent white box

% Clean up axes and add title
tightmap;

% Crop out excess Pacific/Atlantic ocean using projected x-y limits
xlim([-0.39 0.38]);   % Decrease left number (e.g., -0.38) to crop more Pacific Ocean
ylim([0.69 1.48]);    % Adjust bottom/top cropping as needed

% Keep the rectangular frame border visible around the cropped map
set(gca, 'Visible', 'on', 'XTick', [], 'YTick', [], 'Box', 'on', 'LineWidth', 1.5);

% set(gca, 'Visible', 'off');
% title('Canadian Coordinates (Lambert Conformal Conic)', 'FontSize', 14, 'FontWeight', 'bold');

save_fig5 = 0;   % 0 = no, 1 = yes

if save_fig5 == 1
    filetext = 'Fig5_CFI_CanadianFluxSites_SiteOwnershipMap_NoGrid';
    saveplotpath = fullfile(fpath, 'SiteSummary','Full_proposal_Dec2026',filetext);
    type = 'png';
    im_res = 300;
    exportgraphics(fig, [saveplotpath '.' type], 'Resolution',im_res);
    % str_save = ['print -d' type ' -r' num2str(im_res) ' ' saveplotpath '.' type];
    % eval(str_save);
end

%% 4a. (FIGURE 5) Find:
%   (a) Ecosystems type and reported operating status;

SiteVegetation = t.VegetationDescription_IGBP_;    % Ameriflux + self-reported
SiteVegetationShort = t.VegetationAbbreviation_IGBP_;    % Ameriflux + self-reported

classes = unique(SiteVegetation);   % unique long names
classesShort = unique(SiteVegetationShort); % unique abbreviations (should be the same number as long names!)

% find number of unknown/unreported and their indices in main table
ecoUnknown = cellfun(@isempty,SiteVegetationShort);
n_ecoUnknown = sum(ecoUnknown) - 2;    % subtract 2 for the subheaders in column 1 (siteID)
ind_ecoUnknown = find(ecoUnknown);     % includes indices for rows with subheaders in column 1 (siteID)
ind = find(strcmp(t.AmerifluxSiteID,'Sites likely not registered on Ameriflux'));   % identify index dividing Ameriflux and non-Ameriflux sites in spreadsheet
ind_remove = find(ind_ecoUnknown == ind);
ind_ecoUnknown(ind_remove) = [];
ind_ecoUnknown(1) = [];

% remove empty cells (not reported and extra subheader rows), dealt with above
classes(cellfun(@isempty,classes)) = [];
classesShort(cellfun(@isempty,classesShort)) = [];  % use abbreviations

percentVeg = NaN(length(classesShort),1);
numPerClass = NaN(length(classesShort),1);
% classShortName = cell(length(classes),1);

total = 0;
for i = 1:length(classesShort)
    classShort = classesShort{i};
    numPerClass(i) = length(find(strcmp(classShort,SiteVegetationShort)));
    percentVeg(i) = (numPerClass(i)/length(SiteVegetationShort))*100;

    % % get shortened class name
    % tmp = split(classes{i},':');
    % classShortName{i} = strcat(tmp{1},[' (' num2str(numPerClass(i)) ')']);
end

n_ecoKnown = sum(numPerClass);
% check
% n_total = n_ecoKnown + n_ecoUnknown;

percentVeg_rounded = round(percentVeg);
ecoSystems = {'Barren / sparse','Cropland','Closed shrubland','Deciduous forest','Evergreen needleleaf forest','Grassland','Mixed forest','Open shrubland','Urban','Open water / lake','Wetland'}';
mycolors = ["#8C1A66", "#D966B3", "#78AB30", "#C7E0A3", "#5B731F", "#B9E67D", "#954535", "#C19A6B",'#BEBEBE','#005B96']'; % combine shrublands or add colour!!
% mycolors = ["#8C1A66", "#D966B3", "#78AB30", "#C7E0A3", "#5B731F", "#B9E67D", "#954535", "#C19A6B",'#005B96']'; % old, does not include URB (urban)

% manually combine open and closed shrublands (for now)
% numPerClass(3) = numPerClass(3)+numPerClass(8);
% numPerClass(8) = [];
% classesShort{3} = 'SHR';
% classesShort(8,:) = [];

T = table(numPerClass,classesShort,ecoSystems);
% T = table(numPerClass,classesShort,classShortName);%,mycolors);
T_sort = sortrows(T,1,'descend');

% add the "ecosystem not reported or known" row AFTER sorting so it appears
% at bottom of chart
T_sort.numPerClass(end+1) = n_ecoUnknown;
T_sort.classesShort{length(numPerClass)+1} = 'NAN';
T_sort.ecoSystems{length(numPerClass)+1} = 'Not recorded';


% WET
ind_WET = find(strcmp('WET',SiteVegetationShort));
n_WET_active = length(intersect(ind_WET,ind_activeSites));
n_WET_inactive = length(intersect(ind_WET,ind_inactiveSites));
n_WET_unknown = length(intersect(ind_WET,ind_activeUnknown));
% ENF
ind_ENF = find(strcmp('ENF',SiteVegetationShort));
n_ENF_active = length(intersect(ind_ENF,ind_activeSites));
n_ENF_inactive = length(intersect(ind_ENF,ind_inactiveSites));
n_ENF_unknown = length(intersect(ind_ENF,ind_activeUnknown));
% CRO
ind_CRO = find(strcmp('CRO',SiteVegetationShort));
n_CRO_active = length(intersect(ind_CRO,ind_activeSites));
n_CRO_inactive = length(intersect(ind_CRO,ind_inactiveSites));
n_CRO_unknown = length(intersect(ind_CRO,ind_activeUnknown));
% OSH
ind_OSH = find(strcmp('OSH',SiteVegetationShort));
n_OSH_active = length(intersect(ind_OSH,ind_activeSites));
n_OSH_inactive = length(intersect(ind_OSH,ind_inactiveSites));
n_OSH_unknown = length(intersect(ind_OSH,ind_activeUnknown));
% % SHR = OSH + CSH
% ind_OSH = find(strcmp('OSH',SiteVegetationShort));
% ind_CSH = find(strcmp('CSH',SiteVegetationShort));
% ind_SHR = union(ind_OSH,ind_CSH);
% n_SHR_active = length(intersect(ind_SHR,ind_activeSites));
% n_SHR_inactive = length(intersect(ind_SHR,ind_inactiveSites));
% n_SHR_unknown = length(intersect(ind_SHR,ind_activeUnknown));
% WAT
ind_WAT = find(strcmp('WAT',SiteVegetationShort));
n_WAT_active = length(intersect(ind_WAT,ind_activeSites));
n_WAT_inactive = length(intersect(ind_WAT,ind_inactiveSites));
n_WAT_unknown = length(intersect(ind_WAT,ind_activeUnknown));
% GRA
ind_GRA = find(strcmp('GRA',SiteVegetationShort));
n_GRA_active = length(intersect(ind_GRA,ind_activeSites));
n_GRA_inactive = length(intersect(ind_GRA,ind_inactiveSites));
n_GRA_unknown = length(intersect(ind_GRA,ind_activeUnknown));
% DBF
ind_DBF = find(strcmp('DBF',SiteVegetationShort));
n_DBF_active = length(intersect(ind_DBF,ind_activeSites));
n_DBF_inactive = length(intersect(ind_DBF,ind_inactiveSites));
n_DBF_unknown = length(intersect(ind_DBF,ind_activeUnknown));
% MF
ind_MF = find(strcmp('MF',SiteVegetationShort));
n_MF_active = length(intersect(ind_MF,ind_activeSites));
n_MF_inactive = length(intersect(ind_MF,ind_inactiveSites));
n_MF_unknown = length(intersect(ind_MF,ind_activeUnknown));
% BSV
ind_BSV = find(strcmp('BSV',SiteVegetationShort));
n_BSV_active = length(intersect(ind_BSV,ind_activeSites));
n_BSV_inactive = length(intersect(ind_BSV,ind_inactiveSites));
n_BSV_unknown = length(intersect(ind_BSV,ind_activeUnknown));
% URB
ind_URB = find(strcmp('URB',SiteVegetationShort));
n_URB_active = length(intersect(ind_URB,ind_activeSites));
n_URB_inactive = length(intersect(ind_URB,ind_inactiveSites));
n_URB_unknown = length(intersect(ind_URB,ind_activeUnknown));
% CSH
ind_CSH = find(strcmp('CSH',SiteVegetationShort));
n_CSH_active = length(intersect(ind_CSH,ind_activeSites));
n_CSH_inactive = length(intersect(ind_CSH,ind_inactiveSites));
n_CSH_unknown = length(intersect(ind_CSH,ind_activeUnknown));
% NAN
ind_NAN = ind_ecoUnknown;
n_NAN_active = length(intersect(ind_NAN,ind_activeSites));
n_NAN_inactive = length(intersect(ind_NAN,ind_inactiveSites));
n_NAN_unknown = length(intersect(ind_NAN,ind_activeUnknown));

% ****CHECK ORDER!!!****
% each row makes up main category/bar: ecosystem
% each column divides bar into segments based on:
% Active, Inactive, Unknown
allData = [n_WET_active, n_WET_inactive, n_WET_unknown;
           n_ENF_active, n_ENF_inactive, n_ENF_unknown;            
           n_CRO_active, n_CRO_inactive, n_CRO_unknown;
           n_OSH_active, n_OSH_inactive, n_OSH_unknown;
           n_WAT_active, n_WAT_inactive, n_WAT_unknown;
           n_GRA_active, n_GRA_inactive, n_GRA_unknown;
           n_DBF_active, n_DBF_inactive, n_DBF_unknown;
           n_MF_active, n_MF_inactive, n_MF_unknown;
           n_BSV_active, n_BSV_inactive, n_BSV_unknown;
           n_URB_active, n_URB_inactive, n_URB_unknown;
           n_CSH_active, n_CSH_inactive, n_CSH_unknown;
           n_NAN_active, n_NAN_inactive, n_NAN_unknown];

fig = figure(101);
clf(fig);
set(fig, 'Color', 'w', 'Position', [100 100 1500 600]);

% Create stacked bar chart
subplot(1,2,1);
b = barh(categorical(T_sort.ecoSystems, T_sort.ecoSystems), allData, 'stacked', 'BarWidth', 0.8);
% b = barh(categorical(T_sort.ecoSystems, T_sort.ecoSystems), allData, 'stacked', 'BarWidth', 0.8);

% 4. Style each segment with custom colours
colors = {'#005B96', '#78AB30', '#C19A6B'};
for k = 1:length(b)
    b(k).FaceColor = colors{k};
    b(k).EdgeColor = 'w';       % Clean white divider between segments
    b(k).LineWidth = 1.2;
end

% add labels, grid, and legend
xlabel('Number of Flux Tower Sites', 'FontSize', 16); %, 'FontWeight', 'bold');
title('(a) Ecosystem Type and Operating Status', 'FontSize', 20, 'FontWeight', 'bold');

grid on;
set(gca, 'YDir', 'reverse');
set(gca, 'YGrid', 'off', 'XGrid', 'on', 'Box', 'off');

ax = gca;
ax.FontSize = 16;              % Sets X-axis tick font size
% ax.YAxis.FontSize = 15;        % Increases category label font size independently
% ax.YAxis.FontWeight = 'bold';  % Optional: makes category names bold

% add numbers to bars
x_tips = b(end).YEndPoints;    % In barh, YEndPoints stores the horizontal tip coordinates
y_tips = b(end).XEndPoints;    % In barh, XEndPoints stores the vertical bar positions

text(x_tips + 1.0, y_tips, string(T_sort.numPerClass), ...
    'VerticalAlignment', 'middle', ...
    'HorizontalAlignment', 'left', ...
    'FontSize', 15, ...
    'Color', [0.15 0.15 0.15]);
    % 'FontWeight', 'bold', ...
    % 'Color', [0.15 0.15 0.15]);

% Add slight padding to X-axis so the rightmost total label isn't clipped
xlim([0, max(T_sort.numPerClass) * 1.12]);

legend({'Active', 'Inactive', 'Status unknown'}, ...
    'Location', 'east', ...
    'Color', [0.98 0.98 0.98], ...
    'EdgeColor', [0.7 0.7 0.7], ...
    'FontSize', 16);


%% 4b. (FIGURE 5) Find:
%   (b) Data visibility and gas species coverage.

% gas species measurements: define data
allFluxes = t.FluxesMeasured;

tmp = [];
for i = 1:length(allFluxes)
    tmp1 = strrep(allFluxes{i},' ','');
    tmp2 = split(tmp1,',');
    % tmp3 = split(tmp2,'/');
    tmp = [tmp; tmp2];
end
Fluxes = unique(tmp);

CO2_str = 'CO2';
FC_str = 'FC';
CH4_str = 'CH4';
FCH4_str = 'FCH4';
N2O_str = 'N2O';
O3_str = 'O3';

ind_Flux_Any = find(~cellfun(@isempty,t.FluxesMeasured));   % sites with any flux measured

% CO2
ind_1 = contains(t.FluxesMeasured,CO2_str);   % indices of sites with flux named by CO2
ind_2 = contains(t.FluxesMeasured,FC_str);     % indices of sites with flux named by FC
ind_CO2 = ind_1 | ind_2;                % all indices with either 'CO2' or 'FC' denoting the flux
numFC = sum(ind_CO2);                      % number of sites with CO2 measured

% CH4
ind_3 = contains(t.FluxesMeasured,CH4_str);   % indices of sites with flux named by CH4
ind_4 = contains(t.FluxesMeasured,FCH4_str); % indices of sites with flux named by FCH4
ind_CH4 = ind_3 | ind_4;              % all indices with either 'CH4' or 'FCH4' denoting the flux
numFCH4 = sum(ind_CH4);                    % number of sites with CH4 measured

% N2O
ind_N2O = contains(t.FluxesMeasured,N2O_str);   % indices of sites with flux named by FN2O or N2O
numFN2O = sum(ind_N2O);                         % number of sites with N2O measured

%O3
% so far all sites measuring O3 (=1) also measures FC, FCH4, H, LE
ind_O3 = contains(t.FluxesMeasured,O3_str);   % indices of sites with flux named by FO3 or O3
numFO3 = sum(ind_O3);                         % number of sites with O3 measured

% find actual indices for each flux
ind_array_CO2 = find(ind_CO2);             % array of actual indices for sites with CO2
ind_array_CH4 = find(ind_CH4);             % array of actual indices for sites with CH4
ind_array_N2O = find(ind_N2O);                    % array of actual indices for sites with N2O
ind_array_O3 = find(ind_O3);                    % array of actual indices for sites with O3

% find sites with ONLY CO2 and NOT CH4
ind_CO2_only = []; 
for i = 1:length(ind_array_CO2)
    ind_val = ind_array_CO2(i);
    if sum(ismember(ind_array_CH4,ind_val)) == 0
        ind_CO2_only(i) = ind_val;
    else
        ind_CO2_only(i) = NaN;
    end
end
numCO2_only = sum(~isnan(ind_CO2_only));
ind_CO2_only = ind_CO2_only(~isnan(ind_CO2_only));
ind_CO2_only = ind_CO2_only';

% so far all sites that measure CH4 also measure CO2
ind_Flux_CO2_CH4 = ind_CO2 & ind_CH4;
ind_array_CO2_CH4 = find(ind_Flux_CO2_CH4);
numFluxCO2_CH4 = sum(ind_Flux_CO2_CH4);

ind_Flux_CO2_N2O = ind_CO2 & ind_N2O;
ind_array_CO2_N2O = find(ind_Flux_CO2_N2O);
numFluxCO2_N2O = sum(ind_Flux_CO2_N2O);

ind_Flux_CO2_CH4_N2O = ind_CO2 & ind_CH4 & ind_N2O;
ind_array_CO2_CH4_N2O = find(ind_Flux_CO2_CH4_N2O);
numFluxCO2_CH4_N2O = sum(ind_Flux_CO2_CH4_N2O);

% collate data and categories
categories = {'Sites in inventory','Active','Registered with Ameriflux','Data on Ameriflux',...
                'Data on Ameriflux processed using FLUXNET pipeline','Measuring CH4','Measuring N2O'};
dataFrequencies = [n_totalSites, n_activeSites, n_Ameriflux, n_Ameriflux_BASE, n_Ameriflux_Fluxnet,...
                    numFluxCO2_CH4, numFluxCO2_N2O];

% fig = figure(102);
% clf(fig);
% set(fig, 'Color', 'w', 'Position', [100 100 900 600]);

% create the bar chart
n_statusKnown = n_activeSites + n_inactiveSites;
activeLabel = ['Active (of ' num2str(n_statusKnown) ' with\newlineknown status)'];
n_gasKnown = numCO2_only + numFluxCO2_CH4 + numFN2O;

CH4Label = ['Measuring CH_4 (of ' num2str(n_gasKnown) ' \newlineknown fluxes measured)'];
N2OLabel = ['Measuring N_2O (of ' num2str(n_gasKnown) ' \newlineknown fluxes measured)'];

labels = {'Sites in inventory',activeLabel,...
          'Registered\newlinewith Ameriflux',...
          'Data on Ameriflux',...
          'Data on Ameriflux\newlineprocessed using\newlineFLUXNET pipeline',...
          CH4Label,...
          N2OLabel};

% add to figure from previous section
subplot(1,2,2);
b = barh(labels, dataFrequencies, 'BarWidth', 0.7);
set(gca, 'YDir', 'reverse');
yline(5.5, '--', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.5);

% style each segment with custom colours
b.FaceColor = 'flat';
b.EdgeColor = 'none';

colors = [[1 31 75]./255;
            [3 57 108]./255;
            [0 91 150]./255;
            [100 151 177]./255;
            [179 205 224]./255;
            [47 113 61]./255;
            [62 150 81]./255];
b.CData = colors;

xtips = b.XEndPoints;
ytips = b.YEndPoints;

% colors = {'#005B96', '#78AB30', '#C19A6B'};
% for k = 1:length(b)
%     b(k).FaceColor = colors{k};
%     b(k).EdgeColor = 'w';       % Clean white divider between segments
%     b(k).LineWidth = 1.2;
% end

% add labels, grid, and legend
xlabel('Number of Flux Tower Sites', 'FontSize', 16); %, 'FontWeight', 'bold');
title('(b) Data visibility and gas species coverage', 'FontSize', 20, 'FontWeight', 'bold');

grid on;
set(gca, 'YDir', 'reverse');
set(gca, 'YGrid', 'off', 'XGrid', 'on', 'Box', 'off');

ax = gca;
ax.FontSize = 16;              % Sets X-axis tick font size
% ax.YAxis.FontSize = 15;        % Increases category label font size independently
% ax.YAxis.FontWeight = 'bold';  % Optional: makes category names bold

% add numbers to bars
x_tips = b(end).YEndPoints;    % In barh, YEndPoints stores the horizontal tip coordinates
y_tips = b(end).XEndPoints;    % In barh, XEndPoints stores the vertical bar positions

text(x_tips + 1.0, y_tips, string(dataFrequencies), ...
    'VerticalAlignment', 'middle', ...
    'HorizontalAlignment', 'left', ...
    'FontSize', 14, ...
    'Color', [0.15 0.15 0.15]);
    % 'FontWeight', 'bold', ...
    % 'Color', [0.15 0.15 0.15]);

% Add slight padding to X-axis so the rightmost total label isn't clipped
xlim([0, 200]);
xRight = max(xlim) * 0.98;

% Top section label (aligned with top bar, y = 4)
text(xRight, 3.5, 'Data visibility', ...
    'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'middle', ...
    'FontWeight', 'bold', ...
    'FontSize', 16, ...
    'Color', [27 54 93]./255);

% Bottom section label (aligned with bottom bar, y = 1)
text(xRight, 6.5, 'Gas coverage', ...
    'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'middle', ...
    'FontWeight', 'bold', ...
    'FontSize', 16, ...
    'Color', [27 94 58]./255);

% legend({'Active', 'Inactive', 'Status unknown'}, ...
%     'Location', 'southeast', ...
%     'Color', [0.98 0.98 0.98], ...
%     'EdgeColor', [0.7 0.7 0.7], ...
%     'FontSize', 16);

save_fig6 = 0;   % 0 = no, 1 = yes

if save_fig6 == 1
        filetext = 'Fig6_CFI_Ecosystem_Data_GasCoverage';
        saveplotpath = fullfile(fpath, 'SiteSummary','Full_proposal_Dec2026',filetext);
        type = 'png';
        im_res = 300;
        exportgraphics(fig, [saveplotpath '.' type], 'Resolution',im_res);
        % str_save = ['print -d' type ' -r' num2str(im_res) ' ' saveplotpath '.' type];
        % eval(str_save);
end


%% 5. Write stats/data to csv file for spreadsheet (to share)

MetricLabels = [
    "Total Sites";
    "Total Sites (with Coords)";
    "Active Sites";
    "Active Sites (with Coords)";
    "Inactive Sites";
    "Inactive Sites (with Coords)";
    "Active Unknown";
    "Active Unknown (with Coords)";
    "Ameriflux";
    "Ameriflux (with Coords)";
    "Non-Ameriflux";
    "Non-Ameriflux (with Coords)";
    "Ameriflux BASE";
    "Ameriflux no BASE";
    "Ameriflux Fluxnet";
    "Ameriflux no Fluxnet";
    "Ecosystem Known";
    "Ecosystem Unknown";
    "FC";
    "FCH4";
    "CO2 Only";
    "FN2O";
    "FO3";
    "Measured fluxes known"
];

Count = [
    n_totalSites;
    n_totalSites_withCoords;
    n_activeSites;
    n_activeSites_WithCoords;
    n_inactiveSites;
    n_inactiveSites_WithCoords;
    n_activeUnknown;
    n_activeUnknown_WithCoords;
    n_Ameriflux;
    n_Ameriflux_WithCoords;
    n_nonAmeriflux;
    n_nonAmeriflux_WithCoords;
    n_Ameriflux_BASE;
    n_Ameriflux_noBASE;
    n_Ameriflux_Fluxnet;
    n_Ameriflux_noFluxnet;
    n_ecoKnown;
    n_ecoUnknown;
    numFC;
    numFCH4;
    numCO2_only;
    numFN2O;
    numFO3;
    n_gasKnown
];

SummaryTable = table(MetricLabels, Count);

writetable(SummaryTable, fullfile(fpath, 'SiteSummary', 'site_inventory_summary.csv'));


%% OLD TESTING for donut ecosystem figure (use old code to make this for website, stick with bar chart for CFI
% %   4a. (FIGURE 5) Find:
% %   (a) Ecosystems type and reported operating status;
% 
% SiteVegetation = t.VegetationDescription_IGBP_;    % Ameriflux + self-reported
% SiteVegetationShort = t.VegetationAbbreviation_IGBP_;    % Ameriflux + self-reported
% 
% classes = unique(SiteVegetation);   % unique long names
% classesShort = unique(SiteVegetationShort); % unique abbreviations (should be the same number as long names!)
% 
% % find number of unknown/unreported and their indices in main table
% ecoUnknown = cellfun(@isempty,SiteVegetationShort);
% n_ecoUnknown = sum(ecoUnknown) - 2;    % subtract 2 for the subheaders in column 1 (siteID)
% ind_ecoUnknown = find(ecoUnknown);     % includes indices for rows with subheaders in column 1 (siteID)
% ind = find(strcmp(t.AmerifluxSiteID,'Sites likely not registered on Ameriflux'));   % identify index dividing Ameriflux and non-Ameriflux sites in spreadsheet
% ind_remove = find(ind_ecoUnknown == ind);
% ind_ecoUnknown(ind_remove) = [];
% ind_ecoUnknown(1) = [];
% 
% % remove empty cells (not reported and extra subheader rows), dealt with above
% classes(cellfun(@isempty,classes)) = [];
% classesShort(cellfun(@isempty,classesShort)) = [];  % use abbreviations
% 
% percentVeg = NaN(length(classesShort),1);
% numPerClass = NaN(length(classesShort),1);
% % classShortName = cell(length(classes),1);
% 
% total = 0;
% for i = 1:length(classesShort)
%     classShort = classesShort{i};
%     numPerClass(i) = length(find(strcmp(classShort,SiteVegetationShort)));
%     percentVeg(i) = (numPerClass(i)/length(SiteVegetationShort))*100;
% 
%     % % get shortened class name
%     % tmp = split(classes{i},':');
%     % classShortName{i} = strcat(tmp{1},[' (' num2str(numPerClass(i)) ')']);
% end
% 
% n_ecoKnown = sum(numPerClass);
% % check
% % n_total = n_ecoKnown + n_ecoUnknown;
% 
% percentVeg_rounded = round(percentVeg);
% ecoSystems = {'Barren / sparse','Cropland','Closed shrubland','Deciduous forest','Evergreen needleleaf forest','Grassland','Mixed forest','Open shrubland','Urban','Open water / lake','Wetland'}';
% mycolors = ["#8C1A66", "#D966B3", "#78AB30", "#C7E0A3", "#5B731F", "#B9E67D", "#954535", "#C19A6B",'#BEBEBE','#005B96']'; % combine shrublands or add colour!!
% % mycolors = ["#8C1A66", "#D966B3", "#78AB30", "#C7E0A3", "#5B731F", "#B9E67D", "#954535", "#C19A6B",'#005B96']'; % old, does not include URB (urban)
% 
% % manually combine open and closed shrublands (for now)
% % numPerClass(3) = numPerClass(3)+numPerClass(8);
% % numPerClass(8) = [];
% % classesShort{3} = 'SHR';
% % classesShort(8,:) = [];
% 
% T = table(numPerClass,classesShort,ecoSystems);
% % T = table(numPerClass,classesShort,classShortName);%,mycolors);
% T_sort = sortrows(T,1,'descend');
% 
% % add the "ecosystem not reported or known" row AFTER sorting so it appears
% % at bottom of chart
% T_sort.numPerClass(end+1) = n_ecoUnknown;
% T_sort.classesShort{length(numPerClass)+1} = 'NAN';
% T_sort.ecoSystems{length(numPerClass)+1} = 'Not recorded';
% 
% 
% % WET
% ind_WET = find(strcmp('WET',SiteVegetationShort));
% n_WET_active = length(intersect(ind_WET,ind_activeSites));
% n_WET_inactive = length(intersect(ind_WET,ind_inactiveSites));
% n_WET_unknown = length(intersect(ind_WET,ind_activeUnknown));
% % ENF
% ind_ENF = find(strcmp('ENF',SiteVegetationShort));
% n_ENF_active = length(intersect(ind_ENF,ind_activeSites));
% n_ENF_inactive = length(intersect(ind_ENF,ind_inactiveSites));
% n_ENF_unknown = length(intersect(ind_ENF,ind_activeUnknown));
% % CRO
% ind_CRO = find(strcmp('CRO',SiteVegetationShort));
% n_CRO_active = length(intersect(ind_CRO,ind_activeSites));
% n_CRO_inactive = length(intersect(ind_CRO,ind_inactiveSites));
% n_CRO_unknown = length(intersect(ind_CRO,ind_activeUnknown));
% % OSH
% ind_OSH = find(strcmp('OSH',SiteVegetationShort));
% n_OSH_active = length(intersect(ind_OSH,ind_activeSites));
% n_OSH_inactive = length(intersect(ind_OSH,ind_inactiveSites));
% n_OSH_unknown = length(intersect(ind_OSH,ind_activeUnknown));
% % % SHR = OSH + CSH
% % ind_OSH = find(strcmp('OSH',SiteVegetationShort));
% % ind_CSH = find(strcmp('CSH',SiteVegetationShort));
% % ind_SHR = union(ind_OSH,ind_CSH);
% % n_SHR_active = length(intersect(ind_SHR,ind_activeSites));
% % n_SHR_inactive = length(intersect(ind_SHR,ind_inactiveSites));
% % n_SHR_unknown = length(intersect(ind_SHR,ind_activeUnknown));
% % WAT
% ind_WAT = find(strcmp('WAT',SiteVegetationShort));
% n_WAT_active = length(intersect(ind_WAT,ind_activeSites));
% n_WAT_inactive = length(intersect(ind_WAT,ind_inactiveSites));
% n_WAT_unknown = length(intersect(ind_WAT,ind_activeUnknown));
% % GRA
% ind_GRA = find(strcmp('GRA',SiteVegetationShort));
% n_GRA_active = length(intersect(ind_GRA,ind_activeSites));
% n_GRA_inactive = length(intersect(ind_GRA,ind_inactiveSites));
% n_GRA_unknown = length(intersect(ind_GRA,ind_activeUnknown));
% % DBF
% ind_DBF = find(strcmp('DBF',SiteVegetationShort));
% n_DBF_active = length(intersect(ind_DBF,ind_activeSites));
% n_DBF_inactive = length(intersect(ind_DBF,ind_inactiveSites));
% n_DBF_unknown = length(intersect(ind_DBF,ind_activeUnknown));
% % MF
% ind_MF = find(strcmp('MF',SiteVegetationShort));
% n_MF_active = length(intersect(ind_MF,ind_activeSites));
% n_MF_inactive = length(intersect(ind_MF,ind_inactiveSites));
% n_MF_unknown = length(intersect(ind_MF,ind_activeUnknown));
% % BSV
% ind_BSV = find(strcmp('BSV',SiteVegetationShort));
% n_BSV_active = length(intersect(ind_BSV,ind_activeSites));
% n_BSV_inactive = length(intersect(ind_BSV,ind_inactiveSites));
% n_BSV_unknown = length(intersect(ind_BSV,ind_activeUnknown));
% % URB
% ind_URB = find(strcmp('URB',SiteVegetationShort));
% n_URB_active = length(intersect(ind_URB,ind_activeSites));
% n_URB_inactive = length(intersect(ind_URB,ind_inactiveSites));
% n_URB_unknown = length(intersect(ind_URB,ind_activeUnknown));
% % CSH
% ind_CSH = find(strcmp('CSH',SiteVegetationShort));
% n_CSH_active = length(intersect(ind_CSH,ind_activeSites));
% n_CSH_inactive = length(intersect(ind_CSH,ind_inactiveSites));
% n_CSH_unknown = length(intersect(ind_CSH,ind_activeUnknown));
% % NAN
% ind_NAN = ind_ecoUnknown;
% n_NAN_active = length(intersect(ind_NAN,ind_activeSites));
% n_NAN_inactive = length(intersect(ind_NAN,ind_inactiveSites));
% n_NAN_unknown = length(intersect(ind_NAN,ind_activeUnknown));
% 
% % ****CHECK ORDER!!!****
% % each row makes up main category/bar: ecosystem
% % each column divides bar into segments based on:
% % Active, Inactive, Unknown
% allData = [n_ENF_active, n_ENF_inactive, n_ENF_unknown;
%            n_WET_active, n_WET_inactive, n_WET_unknown;
%            n_CRO_active, n_CRO_inactive, n_CRO_unknown;
%            n_OSH_active, n_OSH_inactive, n_OSH_unknown;
%            n_WAT_active, n_WAT_inactive, n_WAT_unknown;
%            n_GRA_active, n_GRA_inactive, n_GRA_unknown;
%            n_DBF_active, n_DBF_inactive, n_DBF_unknown;
%            n_MF_active, n_MF_inactive, n_MF_unknown;
%            n_BSV_active, n_BSV_inactive, n_BSV_unknown;
%            n_URB_active, n_URB_inactive, n_URB_unknown;
%            n_CSH_active, n_CSH_inactive, n_CSH_unknown;
%            n_NAN_active, n_NAN_inactive, n_NAN_unknown];
% 
% 
% fig = figure(101);
% clf(fig);
% % set(fig, 'Color', 'w', 'Position', [100 100 1200 500]);
% 
% subplot(1,2,1);
% 
% % 1. Define 12 base colors (matching the exact 12-row order of allData: ENF through NAN)
% baseHex = [
%     "#1B5E20"; % ENF
%     "#00838F"; % WET
%     "#D96B00"; % CRO
%     "#8D6E63"; % OSH
%     "#005B96"; % WAT
%     "#7CB342"; % GRA
%     "#43A047"; % DBF
%     "#5E35B1"; % MF
%     "#C0CA33"; % BSV
%     "#546E7A"; % URB
%     "#E53935"; % CSH
%     "#757575"  % NAN
% ];
% baseRGB = validatecolor(baseHex, 'multiple');
% 
% % 2. Set transparency levels for [active, inactive, unknown]
% alphas = [1.0, 0.55, 0.25];
% 
% % 3. Match ecosystem labels from T_sort directly to the row order of allData
% allData_codes = {'ENF','WET','CRO','OSH','WAT','GRA','DBF','MF','BSV','URB','CSH','NAN'}';
% [~, loc] = ismember(allData_codes, T_sort.classesShort);
% ecoSystems_ordered = T_sort.ecoSystems(loc); % Automatically includes 'Not recorded' for NAN
% 
% % 4. Build the 36 x 3 color array and place each label ONLY on the 'inactive' (2nd) wedge
% [numRows, numCols] = size(allData);
% colors_rowMajor = zeros(numRows * numCols, 3);
% labels_rowMajor = strings(numRows * numCols, 1);
% 
% idx = 1;
% for r = 1:numRows
%     % Prefer column 2 ('inactive'); if 0, fall back to a non-zero sibling wedge so the label isn't lost
%     rowVals = allData(r, :);
%     if rowVals(2) > 0
%         labelCol = 2;
%     else
%         nonZeroCols = find(rowVals > 0);
%         labelCol = nonZeroCols(ceil(numel(nonZeroCols) / 2));
%     end
% 
%     for c = 1:numCols
%         colors_rowMajor(idx, :) = alphas(c) * baseRGB(r, :) + (1 - alphas(c)) * [1 1 1];
%         if ~isempty(labelCol) && c == labelCol
%             labels_rowMajor(idx) = ecoSystems_ordered{r};
%         end
%         idx = idx + 1;
%     end
% end
% 
% % 5. Flatten row-by-row and filter out zero-count entries
% dataVec       = reshape(allData', [], 1);
% nonZeroIdx    = dataVec > 0;
% dataVec_clean = dataVec(nonZeroIdx);
% colors_clean  = colors_rowMajor(nonZeroIdx, :);
% labels_clean  = labels_rowMajor(nonZeroIdx);
% 
% % 6. Plot donut chart with custom labels only
% innerR = 0.55;
% d = donutchart(dataVec_clean, labels_clean);
% d.ColorOrder  = colors_clean;
% d.InnerRadius = innerR;
% % d.EdgeColor   = [0.85 0.85 0.85]; % Subtle light grey line inside each triple
% % d.LineWidth   = 0.5;
% 
% % old
% d.FontSize = 22;
% d.EdgeColor = "white";
% d.LineWidth = 2;
% d.LabelStyle = "name";
% d.CenterLabel = ["Canadian" "Flux Site" "Ecosystems"];
% d.CenterLabelFontSize = 24;
% % d.StartAngle = -45;
% 
% 
% % 7. Draw thicker dark radial lines between each ecosystem's set of three
% drawnow; % Force MATLAB to finalize the donutchart's exact Position
% axOverlay = axes('Position', d.Position, ...
%                  'Color', 'none', ...
%                  'XLim', [-1 1], 'YLim', [-1 1], ...
%                  'DataAspectRatio', [1 1 1], ...
%                  'Visible', 'off');
% hold(axOverlay, 'on');
% 
% totalVal  = sum(dataVec_clean);
% ecoTotals = sum(allData, 2);
% cumAngle  = pi/2; % donutchart starts at 12 o'clock (pi/2) and goes clockwise
% 
% for r = 1:numRows
%     if ecoTotals(r) > 0
%         [xLine, yLine] = pol2cart([cumAngle, cumAngle], [innerR, 1.0]);
%         plot(axOverlay, xLine, yLine, 'Color', '#222222', 'LineWidth', 1.8);
%         cumAngle = cumAngle - 2 * pi * (ecoTotals(r) / totalVal);
%     end
% end
% hold(axOverlay, 'off');
% 
% 
% fig = figure(101);
% clf(fig);
% set(fig, 'Color', 'w', 'Position', [100 100 1200 500]);
% 
% % Create stacked bar chart
% subplot(1,2,1);
% 
% % **** OLD FIGURE ****
% % b = barh(categorical(T_sort.ecoSystems, T_sort.ecoSystems), allData, 'stacked', 'BarWidth', 0.8);
% % % b = barh(categorical(T_sort.ecoSystems, T_sort.ecoSystems), allData, 'stacked', 'BarWidth', 0.8);
% % 
% % % 4. Style each segment with custom colours
% % colors = {'#005B96', '#78AB30', '#C19A6B'};
% % for k = 1:length(b)
% %     b(k).FaceColor = colors{k};
% %     b(k).EdgeColor = 'w';       % Clean white divider between segments
% %     b(k).LineWidth = 1.2;
% % end
% % 
% % % add labels, grid, and legend
% % xlabel('Number of Flux Tower Sites', 'FontSize', 14); %, 'FontWeight', 'bold');
% 
% 
% % percentVeg_rounded = round(percentVeg);
% % mycolors = ["#8C1A66", "#D966B3", "#78AB30", "#C7E0A3", "#5B731F", "#B9E67D", "#954535", "#C19A6B",'#BEBEBE','#005B96']';
% % % mycolors = ["#8C1A66", "#D966B3", "#78AB30", "#C7E0A3", "#5B731F", "#B9E67D", "#954535", "#C19A6B",'#005B96']'; % old, does not include URB (urban)
% % 
% % T = table(percentVeg_rounded,classShort,mycolors);
% % T_sort = sortrows(T,1,'descend');
% 
% % 1. Define 12 base colors (one per row in allData: ENF through NAN)
% baseHex = [
%     "#1B5E20"; % ENF
%     "#00838F"; % WET
%     "#D96B00"; % CRO
%     "#8D6E63"; % OSH
%     "#005B96"; % WAT
%     "#7CB342"; % GRA
%     "#43A047"; % DBF
%     "#5E35B1"; % MF
%     "#C0CA33"; % BSV
%     "#546E7A"; % URB
%     "#E53935"; % CSH
%     "#757575"  % NAN
% ];
% 
% baseRGB = validatecolor(baseHex, 'multiple'); % Works in R2020b+ (or hex2rgb in R2024a+)
% 
% % 2. Set transparency levels for [active, inactive, unknown]
% alphas = [1.0, 0.55, 0.25];
% 
% % 3. Build the 36 x 3 row-major color matrix
% [numRows, numCols] = size(allData);
% colors_rowMajor = zeros(numRows * numCols, 3);
% 
% idx = 1;
% for r = 1:numRows
%     for c = 1:numCols
%         colors_rowMajor(idx, :) = alphas(c) * baseRGB(r, :) + (1 - alphas(c)) * [1 1 1];
%         idx = idx + 1;
%     end
% end
% 
% % 4. Flatten allData row-by-row so subcategories stay grouped per biome
% % Order: [ENF_active; ENF_inactive; ENF_unknown; WET_active; ...]
% dataVec = reshape(allData', [], 1);
% 
% % 5. Filter out zero-value entries so empty wedges don't clutter labels or shift colors
% nonZeroIdx = dataVec > 0;
% dataVec_clean = dataVec(nonZeroIdx);
% colors_clean  = colors_rowMajor(nonZeroIdx, :);
% 
% % 6. Create and style the donut chart
% % fig = figure('Color', 'w');
% d = donutchart(dataVec_clean);
% d.ColorOrder = colors_clean;
% d.InnerRadius = 0.55; % Adjust hole size (0 to 1)
% 
% d.FontSize = 22;
% d.EdgeColor = "white";
% d.LineWidth = 2;
% d.LabelStyle = "name";
% d.CenterLabel = ["Canadian" "Flux Site" "Ecosystems"];
% d.CenterLabelFontSize = 32;
% d.StartAngle = -45;
% 
% title('(a) Ecosystem Type and Operating Status', 'FontSize', 16, 'FontWeight', 'bold');
% 
% % grid on;
% % set(gca, 'YDir', 'reverse');
% % set(gca, 'YGrid', 'off', 'XGrid', 'on', 'Box', 'off');
% % 
% % ax = gca;
% % ax.FontSize = 12;              % Sets X-axis tick font size
% % % ax.YAxis.FontSize = 15;        % Increases category label font size independently
% % % ax.YAxis.FontWeight = 'bold';  % Optional: makes category names bold
% % 
% % % add numbers to bars
% % x_tips = b(end).YEndPoints;    % In barh, YEndPoints stores the horizontal tip coordinates
% % y_tips = b(end).XEndPoints;    % In barh, XEndPoints stores the vertical bar positions
% % 
% % text(x_tips + 1.0, y_tips, string(T_sort.numPerClass), ...
% %     'VerticalAlignment', 'middle', ...
% %     'HorizontalAlignment', 'left', ...
% %     'FontSize', 15, ...
% %     'Color', [0.15 0.15 0.15]);
% %     % 'FontWeight', 'bold', ...
% %     % 'Color', [0.15 0.15 0.15]);
% % 
% % % Add slight padding to X-axis so the rightmost total label isn't clipped
% % xlim([0, max(T_sort.numPerClass) * 1.12]);
% % 
% % legend({'Active', 'Inactive', 'Status unknown'}, ...
% %     'Location', 'east', ...
% %     'Color', [0.98 0.98 0.98], ...
% %     'EdgeColor', [0.7 0.7 0.7], ...
% %     'FontSize', 13);

