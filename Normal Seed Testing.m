seed = 5;
seq_length = 10000;
window_length = 1;

seq = create_sequence(seed, seq_length); %make the sequence
window_frequency_test(seq,window_length) %run the test


function seq = create_sequence(seed, seq_length)
    p = sym(2); %setting the prime number
    seq = iterate_L(sym(seed), p, seq_length); %create sequence
    seq = double(seq);
end

function counts = window_frequency_test(seq, M)
    num_patterns = 2^M; %number of M-length words

    counts = zeros(1, num_patterns);%make a vector for the tally marks

    num_windows = length(seq) - M + 1;%number of M length windows total (for the for loop)
   
    for i = 1:num_windows %this loop does the sliding window thing

        window = seq(i:i+M-1); %sets up the window as sorta a vector thing (iterating i does the sliding)

        index = 0;
        for j = 1:M %takes the word and converts it from bin to dec
            index = 2*index + window(j);
        end

        %adds up the word counts
        counts(index + 1) = counts(index + 1) + 1;
    end

end

%sequence creation helper functions
function values = iterate_L(x, p, iterations)
    values = zeros(1, iterations, 'sym'); %make a vector to store the seq

    for k = 1:iterations %populate the vector
        values(k) = L(x, p);
        x = f(x, p, iterations);
    end
end

function val = L(x, p)
    val = mod(x, p); %all this function does is mod a number
end

function y = f(x, p, s) %choose a recursive function to iterate through
    ps = p^s;
    y = mod((0.5*x^p - 0.5*x), ps);
    %y = mod(((3*x^2-x)/2)+1, p^s);
end