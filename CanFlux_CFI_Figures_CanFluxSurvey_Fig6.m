% CanFlux_CFI_Figures_CanFluxSurvey_Fig6_v2.m
%
% Largely based on createCAFluxSiteMap.m
%
% Rosie Howard
% 18 November 2026

% Section list:
%   0. Extract data from relevant spreadsheet
%   1. Find active vs. historical vs. known
%   2a. Network (Ameriflux)
%   2b. BASE data (on Ameriflux)
%   2c. Processing (FLUXNET)
%   3. Plotting for figure 4 (CFI): Flux site with Ameriflux/FLUXNET and active/inactive info
%   4a. Plotting for figure 5 (CFI): (a) Ecosystems type and reported operating status; (b) Data visibility and gas species coverage.
%   4b. Plotting for figure 5 (CFI): (b) Data visibility and gas species coverage.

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

fname_18Nov2026 = 'Canadian-Flux-Sites_DownloadedFromGoogleSheet18Nov2026_NotIncludingProposedSites.tsv';   % Ameriflux + self-reported (not including proposed sites) -> for CFI proposal
w = warning('off', 'MATLAB:table:ModifiedAndSavedVarnames');
t = readtable(fullfile(fpath,fname_18Nov2026), "FileType","text",'Delimiter', '\t');                    % does not include proposed towers

fname_ORIG_17Sept2025 = 'Canadian-Flux-Sites_17Sept2025_ORIG_forComparison.tsv';
v = readtable(fullfile(fpath,fname_ORIG_17Sept2025), "FileType","text",'Delimiter', '\t');

fname_18Nov2026_incProposedSites = 'Canadian-Flux-Sites_DownloadedFromGoogleSheet18Nov2026_IncludingProposedSites.tsv';
x = readtable(fullfile(fpath,fname_18Nov2026_incProposedSites), "FileType","text",'Delimiter', '\t');   % includes proposed towers

% fname_Baldocchi = 'CanadianSites_Baldocchi2025.csv';
% t = readtable(fullfile(fpath,fname_Baldocchi),'Delimiter', ',');

addpath(genpath(fpath));