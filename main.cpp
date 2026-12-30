#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>
#include "blosum.h"

using namespace std;

typedef vector<vector<int>> Chromosome;

vector<string> readInstance(const string& filename) {
    vector<string> sequences;
    string line;

    filesystem::path path = filesystem::current_path()/ "Instances" / filename;
    ifstream file(path);

    if (!file.is_open()) {
        cout << "ERROR: File couldnt be opened!" << endl;
        return sequences;
    }

    while (getline(file, line)) {
        if (line.substr(0, 3) == "\xEF\xBB\xBF") line.erase(0, 3);

        if (!line.empty()) sequences.push_back(line);
    }

    file.close();

    return sequences;
}

vector<vector<int>> generateIndividual(vector<string> sequences) {

        // Losowanie
        static mt19937 gen(random_device{}());

        // Znalezienie najdluzszej sekwencji i sumy dlugosci
        int maxLength = 0;
        int sumLength = 0;

        for (const string& seq : sequences) {
            maxLength = max(maxLength, (int)seq.length());
            sumLength += seq.length();
        }

        // Losowa dlugosc chromosomu
        int h = max(1, (maxLength + 4) / 5);
        int maxExtra = min(h, sumLength - maxLength);

        uniform_int_distribution<int> dist(0, maxExtra);

        int L = maxLength + dist(gen);

        // Tworzenie macierzy wypelnionej zerami
        vector<vector<int>> chromosome(sequences.size(), vector<int>(L, 0));

        // Losowanie pozycji jedynek dla kazdego wiersza
        for (int i = 0; i < sequences.size(); i++) {

            vector<int> positions(L);

            for (int j = 0; j < L; j++) {
                positions[j] = j;
            }

            shuffle(positions.begin(), positions.end(), gen);

            for (int j = 0; j < sequences[i].length(); j++) {
                chromosome[i][positions[j]] = 1;
            }
        }

        // Usuwanie kolumn skladajacych sie z samych zer
        vector<vector<int>> result(sequences.size());

        for (int col = 0; col < L; col++) {

            bool hasOne = false;

            for (int row = 0; row < sequences.size(); row++) {
                if (chromosome[row][col] == 1) {
                    hasOne = true;
                    break;
                }
            }

            if (hasOne) {
                for (int row = 0; row < sequences.size(); row++) {
                    result[row].push_back(chromosome[row][col]);
                }
            }
        }

        return result;
    }

int calculateFitness(const Chromosome& chromosome, const vector<string>& sequences) {
    if (chromosome.empty() || chromosome[0].empty()) return 0;

    size_t k = chromosome.size();       // Liczba sekwencji
    size_t L = chromosome[0].size();    // Długość dopasowania (liczba kolumn)
    vector<size_t> p(k, 0);    // Wektor liczby wykorzystanych liter
    vector<char> colChars(k);           // Wektor przechowujący znaki luk i aminokwasów w bieżącej kolumnie
    int SP = 0;

    // Odwarzanie znaków aminokwasów w bieżącej
    for (size_t col = 0; col < L; ++col) {
        for (size_t i = 0; i < k; ++i) {
            if (chromosome[i][col] == 1) {
                colChars[i] = sequences[i][p[i]];
                p[i]++;
            } else {
                colChars[i] = '-';
            }
        }

        // Sum-of-Pairs
        for (size_t i = 0; i < k; ++i) {
            for (size_t j = i + 1; j < k; ++j) {
                SP += blosum::score(colChars[i], colChars[j]);
            }
        }
    }

    return SP;
}

int main() {
    string filename;

    cout << "Enter the name of the instance: ";
    cin >> filename;

    filename += ".txt";

    vector<string> sequences = readInstance(filename);

    cout << "Number of sequences: " << sequences.size() << endl;

    for (const string& sequence : sequences) {
        cout << sequence << endl;
    }

    vector<vector<int>> chromosome = generateIndividual(sequences);

    cout << "\nWygenerowany osobnik:\n";

    for (const auto& row : chromosome) {
        for (int bit : row) {
            cout << bit << " ";
        }
        cout << endl;
    }
    //cout << blosum::score('A', 'A') << endl;
}