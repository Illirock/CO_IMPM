#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <filesystem>
#include "blosum.h"

using namespace std;

vector<string> readInstance(string filename) {

    vector<string> sequences;
    string line;

    // Sciezka do pliku
    filesystem::path path = filesystem::current_path()
        / "Instances" / filename;

    ifstream file("../../../Instances/" + filename);

    if (!file.is_open()) {
        cout << "BLAD: Nie udalo sie otworzyc pliku!" << endl;
        return sequences;
    }

    while (getline(file, line)) {
        if (line.substr(0, 3) == "\xEF\xBB\xBF") line.erase(0, 3);

        if (!line.empty()) {
            sequences.push_back(line);
        }
    }

    file.close();

    return sequences;
}



int main() {
    string filename;

    cout << "Podaj nazwe instancji: ";
    cin >> filename;

    filename += ".txt";

    vector<string> sequences = readInstance(filename);

    cout << "\nLiczba sekwencji: "
        << sequences.size() << endl;

    for (const string& sequence : sequences) {
        cout << sequence << endl;
    }
    //cout << blosum::score('A', 'A') << endl;
}