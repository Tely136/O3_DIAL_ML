clc; clearvars;

rng(0)

train              = true; %[control:checkbox:9989]{"position":[22,26]}
create_new_dataset = false; %[control:checkbox:846e]{"position":[22,27]}
alt_bounds = [700 6500]; %[control:rangeslider:967e]{"position":[14,24]}
n_bins     = 200;

feature_labels   = ["On" "Off" "log(off/on)" "fine slope" "broad slope" "alt"];
feautures_to_use = [ false  false        false           true          false      false]; %[control:checkbox:88dc]{"position":[22,27]} %[control:checkbox:26b2]{"position":[29,34]} %[control:checkbox:7ddd]{"position":[42,47]} %[control:checkbox:3085]{"position":[58,62]} %[control:checkbox:4257]{"position":[72,77]} %[control:checkbox:7522]{"position":[83,88]}

n_features = sum(feautures_to_use);
%%
%[text] set paths
root_folder   = "C:\Users\tely1\PhD\O3_DIAL_ML\";
data_folder   = "C:\Users\tely1\PhD\data\te_dial\o3"; %[control:filebrowser:678e]{"position":[17,53]}
profile_folder   = fullfile(root_folder, "profiles/");
output_folder    = fullfile(root_folder, "cnn_from_scratch/outputs/my_test/");

net_path = fullfile(root_folder, "dial_cnn.mat");

addpath(genpath(root_folder));

if create_new_dataset == true
    create_dataset(data_folder, profile_folder, alt_bounds);
end
%[text] define altitude grid
altitude_m = linspace(alt_bounds(1), alt_bounds(2), n_bins);
%%
%[text] load profiles
files = dir(fullfile(profile_folder,"o3_processed_*_prof*.mat"));
pat = digitsPattern(8);

% time, channel batch format
X = zeros(n_bins,n_features,0);
Y = zeros(n_bins,1,0);

day = strings(0,1);
paths = strings(0,1);

rejected_reason = strings(0,1);

for prof_id = 1:numel(files)
    profile_path = string(fullfile(files(prof_id).folder, files(prof_id).name));

    try
        date_token = extract(files(prof_id).name,pat);
        data = load(profile_path,"mg_on_fr","mg_off_fr","N_o3_fr_mg","z_grid");
    
        z = data.z_grid;
    
        first = find(z <= altitude_m(1), 1, "last");
        last  = find(z >= altitude_m(end), 1, "first");
    
        signals = [data.mg_on_fr(first:last), data.mg_off_fr(first:last)];
        assert(all(isfinite(signals),"all") && all(signals > 0,"all"),"Signals must be finite and positive throughout the retrieval interval.");
        signals_interp = log(interp1(z(first:last), signals, altitude_m, "linear"));
    
        log_ratio   = signals_interp(:,2) - signals_interp(:,1);
        slope_fine  = gradient(movmean(log_ratio,5),altitude_m);
        slope_broad = gradient(movmean(log_ratio,15),altitude_m);
        input       = [signals_interp, log_ratio, slope_fine, slope_broad, altitude_m(:)/1000];
        input(:, ~feautures_to_use) = [];
    
        target = double(data.N_o3_fr_mg(:));
    
        assert(all(isfinite(target(first:last))) && all(target(first:last) > 0), "ozone values must be finite in retrieval interval");
    
        % interpolate target (NO3), to new altitude grid
        target_interp = log(interp1(z(first:last), target(first:last), altitude_m));
        profile_day = string(date_token{1});
    
        X(:,:,end+1) = input;
        Y(:,:,end+1) = target_interp;
        day(end+1,1) = profile_day;
        paths(end+1,1) = profile_path;

    catch exception
        rejected_reason(end+1,1) = string(exception.message);

    end
end

fprintf("Loaded %d profiles; rejected %d.\n", numel(day), numel(rejected_reason));
%%
%[text] Separate training, validation, and test data
days = unique(day);

% consider removing
assert(numel(days) >= 3, "Need at least three days of data");

days_permute = days(randperm(numel(days)));

% need to make this clear and not hardcoded
n_train_days = min(numel(days_permute)-2,max(1,floor(0.70*numel(days_permute))));
n_val_days   = min(numel(days_permute)-n_train_days-1,max(1,floor(0.15*numel(days_permute))));

id_train = ismember(day,days_permute(1:n_train_days));
id_val   = ismember(day,days_permute(n_train_days+(1:n_val_days)));
id_test  = ~(id_train | id_val);

split = repmat("test", numel(day),1);
split(id_train) = "train";
split(id_val)   = "validation";

manifest = table(paths, day, split);
fprintf("Profiles: %d train, %d validation, %d test.\n", sum(id_train), sum(id_val), sum(id_test));
%%
%[text] Normalize data, using only training data
% Take average across T (alt) and B dimensions, returning value per Channel
scaling.inputMean  = mean(X(:,:,id_train), [1 3]);
scaling.targetMean = mean(Y(:,:,id_train), "all");

% Take max STD across T (alt) and B dimensions, returning value per Channel, min at 1e-6
scaling.inputStd   = max(std(X(:,:,id_train), 0, [1 3]), 1e-6);
scaling.targetStd  = max(std(Y(:,:,id_train), 0, "all"), 1e-6);

X_scaled = (X - scaling.inputMean) ./ scaling.inputStd;
Y_scaled = (Y - scaling.targetMean) ./ scaling.targetStd;
%%
%[text] Define neural network
layers = [
    sequenceInputLayer(n_features,Normalization="none")

    convolution1dLayer(5,24,DilationFactor=1,Padding="same")
    reluLayer

    convolution1dLayer(5,24,DilationFactor=2,Padding="same")
    reluLayer

    convolution1dLayer(5,24,DilationFactor=4,Padding="same")
    reluLayer

    convolution1dLayer(5,24,DilationFactor=8,Padding="same")
    reluLayer

    convolution1dLayer(1,1)
];
%%
%[text] Training options
initial_learn_rate  = 3e-4;
max_epochs          = 400;
minibatch_size      = 8;
validation_patience = 80;
% plots = "none";
plots = "training-progress";

% define this
steps_per_epoch = max(1, floor(sum(id_train) / minibatch_size));

% learn effect of all options
training = trainingOptions("adam", ...
    InitialLearnRate     = initial_learn_rate, ...
    MaxEpochs            = max_epochs, ...
    MiniBatchSize        = minibatch_size, ...
    Shuffle              = "every-epoch", ...
    LearnRateSchedule    = "piecewise", ...
    LearnRateDropPeriod  = 60, ...
    LearnRateDropFactor  = 0.5, ...
    GradientThreshold    = 1, ...
    ValidationData       = {X_scaled(:,:,id_val),Y_scaled(:,:,id_val)}, ...
    ValidationFrequency  = steps_per_epoch, ...
    ValidationPatience   = validation_patience, ...
    OutputNetwork        = "best-validation", ...
    InputDataFormats     = "TCB", ...
    TargetDataFormats    = "TCB", ...
    ExecutionEnvironment = "cpu", ...
    Plots                = plots ...
);
%%
%[text] Train
if train == true
    net = trainnet(X_scaled(:,:,id_train), Y_scaled(:,:,id_train), layers, "mse", training);

    save(net_path,"net","training","layers");
    fprintf("Saved network to %s\n",net_path);
    
else
    load(net_path)
    fprintf("Loaded network from %s\n",net_path)

end
%%
%[text] Validation
validation_scaled   = minibatchpredict(net, X_scaled(:,:,id_val), InputDataFormats="TCB", OutputDataFormats="TCB");
validationLogMSE    = mean((validation_scaled - Y_scaled(:,:,id_val)).^2, "all");

fprintf("Validation log MSE: %.4f", validationLogMSE);
%%
%[text] Test profile evaluation
prediction_scaled = minibatchpredict(net, X_scaled(:,:,id_test), InputDataFormats="TCB", OutputDataFormats="TCB");
predicted         = exp(double(prediction_scaled) * scaling.targetStd + scaling.targetMean);
observed          = exp(Y(:,:,id_test));

assert(all(isfinite(predicted),"all"), "Nonfinite predictions");
%%
%[text] Plot results
% need to view the input profiles
n_test = numel(find(id_test));
prof_id = 27; %[control:slider:1cff]{"position":[11,13]}

feature_labels_used_id = find(feautures_to_use);

figure
hold on
for i = 1:n_features
    plot(X(:,i,prof_id),altitude_m, 'DisplayName',feature_labels(feature_labels_used_id(i)))
end
hold off
legend
grid on
ylabel("altitude (m)")

figure
hold on
for i = 1:n_features
    plot(X_scaled(:,i,prof_id),altitude_m, 'DisplayName',feature_labels(feature_labels_used_id(i)))
end
hold off
legend
grid on
xlim([-2 3])
xlabel("value")
ylabel("altitude (m)")

figure;
plot(observed(:,1,prof_id), altitude_m, "k-")
hold on
plot(predicted(:,1,prof_id), altitude_m, "r--", LineWidth=1.2);
hold off
ylim([min(altitude_m) max(altitude_m)]);

xlabel("Ozone number density (m^{-3})");
ylabel("Altitude (m)");
grid("on")
legend(["Reference", "CNN"], Location='best')

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright"}
%---
%[control:checkbox:9989]
%   data: {"defaultValue":false,"label":"train","run":"Nothing"}
%---
%[control:checkbox:846e]
%   data: {"defaultValue":false,"label":"create_new_dataset","run":"Nothing"}
%---
%[control:rangeslider:967e]
%   data: {"defaultValue":"[1000 2500]","label":"alt_bounds","max":10000,"min":0,"run":"Nothing","runOn":"ValueChanged","step":100}
%---
%[control:checkbox:88dc]
%   data: {"defaultValue":true,"label":"Check box","run":"Nothing"}
%---
%[control:checkbox:26b2]
%   data: {"defaultValue":true,"label":"Check box","run":"Nothing"}
%---
%[control:checkbox:7ddd]
%   data: {"defaultValue":true,"label":"Check box","run":"Nothing"}
%---
%[control:checkbox:3085]
%   data: {"defaultValue":true,"label":"Check box","run":"Nothing"}
%---
%[control:checkbox:4257]
%   data: {"defaultValue":true,"label":"Check box","run":"Nothing"}
%---
%[control:checkbox:7522]
%   data: {"defaultValue":true,"label":"Check box","run":"Nothing"}
%---
%[control:filebrowser:678e]
%   data: {"browserType":"Folder","defaultValue":"\"\"","label":"","run":"Nothing"}
%---
%[control:slider:1cff]
%   data: {"defaultValue":1,"label":"i","max":113,"maxLinkedVariable":"n_test","min":1,"run":"Section","runOn":"ValueChanged","step":1}
%---
