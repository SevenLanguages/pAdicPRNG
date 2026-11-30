%testing constants
window_length = 2;
M = 12;
N = 120;

%probability constants
sigma_1 = sqrt(5*N - 7) / 4;
sigma_2 = sqrt(N + 1) / 4;
mu = (N-1)/4;
q_values = [1, 2, 3];

%setting up total number of seeds
num_seeds = 2^M;

%make a place to store the tuple counts
counts_by_seed = zeros(num_seeds, 2^window_length);   %each seed gets a row w/ 4 entries

for seed = 0:(num_seeds-1) %go through each seed
    seq = create_sequence(seed, N); %create the associated sequence               
    counts_by_seed(seed+1, :) = window_frequency_test(seq, window_length); %count the tuples for the seq
    if mod(seed + 1, 100) == 0
        fprintf('%d/%d computed\n', seed + 1, num_seeds); %sanity check cause this code takes a bajillion years to run
    end
end

%now we run tests 
for q = q_values
    pass_00 = abs(counts_by_seed(:,1) - mu) <= q*sigma_1; %(2^M) length vector with 1 in nth pos. if seed n passes 00 test and 0 in nth spot otherwise
    pass_01 = abs(counts_by_seed(:,2) - mu) <= q*sigma_2; %same for 01
    pass_10 = abs(counts_by_seed(:,3) - mu) <= q*sigma_2; %same for 10
    pass_11 = abs(counts_by_seed(:,4) - mu) <= q*sigma_1; %same for 11

    num_passes_00 = sum(pass_00); %num of seeds actually passing 00 test
    num_passes_01 = sum(pass_01); %same for  01
    num_passes_10 = sum(pass_10); %same for 10
    num_passes_11 = sum(pass_11); %same for 11

    %print all the results
    fprintf('q = %g\n', q);
    fprintf('  00: %d\n', num_passes_00);
    fprintf('  01: %d\n', num_passes_01);
    fprintf('  10: %d\n', num_passes_10);
    fprintf('  11: %d\n', num_passes_11);
end


%sequence creation functions
function seq = create_sequence(seed, seq_length)
    p = sym(2);
    seq = iterate_L(seed, p, seq_length);
    seq = double(seq);
end

function values = iterate_L(x, p, iterations)
    values = zeros(1, iterations, 'sym');
    for k = 1:iterations
        values(k) = L(x, p);
        x = f(x, p, iterations + 2);
    end
end

function val = L(x, p)
    val = mod(x, p);
end

%here you can pick which function to actually run recursively!
function y = f(x, p, s)
    %y = mod(((3*x^2-x)/2)+1, p^s);
    y = mod((x^2-x)/2, p^s);
end


%tuple counting function
function counts = window_frequency_test(seq, window_len)
    counts = zeros(1, 2^window_len); %makes a vector with width 4 of 0s
    num_windows = length(seq) - window_len + 1; %sets up total number of windows again cause we didnt actually pass that
    for i = 1:num_windows %for each window
        window = seq(i:i+window_len-1); %build the window
        index = 0; %set an index
        %convert the binary living in the window to a base 10 number
        for j = 1:window_len
            index = 2*index + window(j);
        end
        counts(index + 1) = counts(index + 1) + 1; %update counts in the nth spot if the integer in the window was n.
    end
end