class Box {
public: 
    int L;                                  //box length
    int H;                                  //box height
    int W;                                  //box width
    double *l_grid, *h_grid, *w_grid;                                 

    Box(int Length, int Height, int Width); //constructor

    ~Box();                                 //deconstructor

    //returns mass in box
    double FindMass(double density); 
private:
    //returns box volume
    double BoxVolume(int Length, int Height, int Width);
};


//constructor
Box :: Box (int Length, int Height, int Width):
    L(Length),
    H(Height),
    W(Width){
        l_grid = new double[6];
        h_grid = new double[6];
        w_grid = new double[6];

        for (int i = 0; i<=5; i++){
            l_grid[i] = i*(L/5.0);
            h_grid[i] = i*(H/5.0);
            w_grid[i] = i*(W/5.0);
        }
    };


//deconstructor
Box :: ~Box (){
    delete[] l_grid;
    delete[] h_grid;
    delete[] w_grid;
};




