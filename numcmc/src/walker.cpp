#include "numcmc/walker.h"

namespace nu {
Walker::Walker(int ndim) { this->ndim = ndim; };
Walker::Walker(int ndim, std::vector<double> initial_position) {
    this->ndim = ndim;
    this->setPos(initial_position);
};
Walker::~Walker(){};

std::vector<double> Walker::getPos(int n) { return this->history[n - 1]; }

std::vector<double> Walker::getPos() { return this->pos; }

int Walker::getSteps() { return this->steps; }

int Walker::setPos(std::vector<double> new_pos) {
    return this->setPos(new_pos, std::numeric_limits<double>::quiet_NaN());
}

int Walker::setPos(std::vector<double> new_pos, double new_logp) {
    this->pos = new_pos;
    this->logp = new_logp;
    if (this->keepHistory) {
        this->history.push_back(new_pos);
        this->logpHistory.push_back(new_logp);
    }
    this->steps++;

    return 1;
}

void Walker::setKeepHistory(bool keep) {
    this->keepHistory = keep;
    if (!keep) {
        // Released, not only emptied: a long chain's history is most of the sampler's memory.
        std::vector<std::vector<double> >().swap(this->history);
        std::vector<double>().swap(this->logpHistory);
    }
}

int Walker::clearHistory() {
    this->history.clear();
    this->logpHistory.clear();
    this->steps = 1;
    if (this->keepHistory) {
        this->history.push_back(pos);
        this->logpHistory.push_back(logp);
    }
    return 1;
}

}  // namespace nu
