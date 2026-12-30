#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <filesystem>
#include "blosum.h"

using namespace std;

typedef vector<vector<int>> Chromosome;

vector<string> readInstance(string filename) {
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
    //cout << blosum::score('A', 'A') << endl;
}