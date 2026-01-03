/*
Kita akan membuat simulasi sederhana di bahasa c++
yaitu simulasi fisika fluida terutama
persamaan navier stokes dan gw pakai 3d perhitungan
cuma gw batasin sampai 100 loops saja
karna gw pakai arch linux karna ngeri saja sampai 100% cpu
*/

// Import libary yang di perlukan //
#include <iostream>
#include <vector>
#include <cmath>
#include <random>
#include <chrono>

/*
Apa sih itu persamaan navier stokes di fluida fisika?
jadi persamaan ini membahas serangkaian differensial parsial
non linear yang menjelaskan gerakan cairan dan gas dengan
menggabungkan hukum kekekalan massa dan momentum, mempertimbangkan gaya
seoerti tekanan, gesekan, dan gaya eksternetal untuk memprediksi kecepatan, tekanan, 
dan variabel fluida lain nya.
*/

// Kita akan membuat lebih modular dengan sistem kelas //
// Karna gw pakai satu file jadi ya terpaksa pakai sistem kelas biar rapih //
class navier_stokes_3d_simulasi {
	private:
        // Bagian U, V, dan W //
		// Adalah bagian velocity komponen //
		std::vector<std::vector<std::vector<double>>> u; // Momentum x //
		std::vector<std::vector<std::vector<double>>> v; // Momentum y //
		std::vector<std::vector<std::vector<double>>> w; // Momentum z //
		
		double dx; // derivatif x //
		double dy; // derivatif y //
		double dz; // derivatif z //
		double dt; // jarak waktu kecil antar satu langkah //

		std::vector<std::vector<std::vector<double>>> p; // tekanan //
		std::vector<std::vector<std::vector<double>>> rho;
	
	public:
		// Membuat konstruktor //
		navier_stokes_3d_simulasi (
				double dx_,
				double dy_,
				double dz_,
				double dt_,
				const std::vector<std::vector<std::vector<double>>>& p_,
				size_t nx,
				size_t ny,
				size_t nz
			)
			: dx(dx_), dy(dy_), dz(dz_), dt(dt_), p(p_)
		{
			// Inisialisasi vektor dengan ukuran yang tepat //
			u.resize(nx, std::vector<std::vector<double>>(ny, std::vector<double>(nz, 0.0)));
			v.resize(nx, std::vector<std::vector<double>>(ny, std::vector<double>(nz, 0.0)));
			w.resize(nx, std::vector<std::vector<double>>(ny, std::vector<double>(nz, 0.0)));
			rho.resize(nx, std::vector<std::vector<double>>(ny, std::vector<double>(nz, 1.0)));
			
			// Inisialisasi dengan nilai random kecil //
			std::random_device rd;
			std::mt19937 gen(rd());
			std::uniform_real_distribution<> dis(0.1, 1.0);
			
			for (size_t i = 0; i < nx; i++) {
				for (size_t j = 0; j < ny; j++) {
					for (size_t k = 0; k < nz; k++) {
						u[i][j][k] = dis(gen);
						v[i][j][k] = dis(gen);
						w[i][j][k] = dis(gen);
						rho[i][j][k] = 1.0 + dis(gen) * 0.1;
					}
				}
			}
		}

	// Membuat persamaan Continuity //
	std::vector<std::vector<std::vector<double>>> persamaan_continuity(
			double dx,
		    double dy,
		    double dz,
		    double dt,
		    double p
		) {
            
			size_t nx = u.size();
			size_t ny = u[0].size();
			size_t nz = u[0][0].size();
            
			// Disini gw akan membuat lebih random angka nya //
			std::random_device rd;
			std::mt19937 gen(rd());
			std::uniform_real_distribution <> dis(0.0, 100.0);
			
			std::vector<std::vector<std::vector<double>>> rho_baru(nx, 
				std::vector<std::vector<double>>(ny,
			    std::vector<double>(nz)));
			std::vector<std::vector<std::vector<double>>>  drho_dt(nx, 
				std::vector<std::vector<double>>(ny,
			    std::vector<double>(nz)));
   
			for (size_t i = 1; i < nx - 1; i++) {
				for (size_t j = 1; j < ny - 1; j++) {
				    for (size_t k = 1; k < nz - 1; k++) {
					    // untuk sisi X //
					    double dhro_dx = (
						    (rho[i+1][j][k] * u[i+1][j][k]
							    - rho[i-1][j][k] * u[i-1][j][k]) / (2.0 * dx)
					    );
					
					    // untuk sisi Y //
					    double dhro_y = (
						    (rho[i][j+1][k] * v[i][j+1][k]
							    - rho[i][j-1][k] * v[i][j-1][k]) / (2.0 * dy)
							);
                        
						// untuk sisi Z //
					    double dhro_z = (
							(rho[i][j][k+1] * w[i][j][k+1]
							- rho[i][j][k-1] * w[i][j][k-1]) / (2.0 * dz)
						); 

						// Jumlahkan semua perhitungan nya //
					    drho_dt[i][j][k] = -(dhro_dx + dhro_y + dhro_z);

					    rho_baru[i][j][k] = rho[i][j][k] + dt * drho_dt[i][j][k];
				    }
			    }
			}

		return rho_baru;
	}

		// Membuat perhitungan momentum x //

		/*
		Apa sih kegunaan membuat perhitungan momentum ini?
		kegunaan nya itu menguraikan hukum newton ke dua untuk fluida
		3 arah (btw gw pakai 2 arah cuma formal nya 3 arah di wikipedia)
		dimana di setiap persamaan menggambarkan bagaimana gaya (tekanan, gaya, dan juga viskositas)
		mempengaruhi  perubahan kecepatan fluida di sepanjang sumbu x, y, dan z secara terpisah
		*/

		std::vector<std::vector<std::vector<double>>> momentum_fluida_x(
			double dx,
			double dy,
			double dz,
			double dt,
			const std::vector<std::vector<std::vector<double>>> p
		) {
            
			// Kita akan membuat nya lebih acak variabel nya //
			// Cuma nanti ada batas nya //
			std::random_device rd;
			std::mt19937 gen(rd());
			std::uniform_real_distribution <> dis(0.0, 100.0);

			size_t nx = u.size();
			size_t ny = u[0].size();
			size_t nz = u[0][0].size();

			std::vector<std::vector<std::vector<double>>> momentum_x_baru(nx, 
				std::vector<std::vector<double>>(ny,
			std::vector<double>(nz)));

			double dp_dx;
			double flux_x;
			double flux_y;
			double flux_z;
			double viscosity = 0.0;
			
            // Melakukan loop setiap perhitungan koordinat kartesius x,y, dan z //
			for (size_t i = 1; i < nx - 1; i++) {
				for (size_t j = 1; j < ny - 1; j++) {
					for (size_t k = 1; k < nz - 1; k++) {
				    
					// Ini bagian inti perhitungan nya momentum //
					double momentum_x_lama = rho[i][j][k] * u[i][j][k];
					
					flux_x = (
						rho[i+1][j][k] * u[i+1][j][k] * u[i+1][j][k] 
						- rho[i-1][j][k] * u[i-1][j][k] * u[i-1][j][k]
					) / (2.0 * dx);

					flux_y = (
						rho[i][j+1][k] * u[i][j+1][k] * v[i][j+1][k]
						- rho[i][j-1][k] * u[i][j-1][k] * v[i][j-1][k]
					) / (2.0 * dy);

					flux_z = (
						rho[i][j][k+1] * u[i][j][k+1] * w[i][j][k+1] 
						- rho[i][j][k-1] * u[i][j][k-1] * w[i][j][k-1]
					) / (2.0 * dz);

					dp_dx = (p[i+1][j][k] - p[i-1][j][k]) / (2.0 * dx);

					momentum_x_baru[i][j][k] = momentum_x_lama + dt * (
						- flux_x - flux_y - flux_z - dp_dx + viscosity
					);

					momentum_x_baru[i][j][k] = momentum_x_baru[i][j][k] / rho[i][j][k];
				}
			}
		}
		return momentum_x_baru;
	}

	// Membuat momentum Y //
	std::vector<std::vector<std::vector<double>>> momentum_fluida_y (
		double dx,
		double dy,
		double dz,
		double dt,
		const std::vector<std::vector<std::vector<double>>> p
	) { 
		// Kita akan membuat nya lebih acak variabel nya //
		// Cuma nanti ada batas nya //
		std::random_device rd;
		std::mt19937 gen(rd());
		std::uniform_real_distribution <> dis(0.0, 100.0);

		size_t nx = u.size();
		size_t ny = u[0].size();
		size_t nz = u[0][0].size();

		std::vector<std::vector<std::vector<double>>> momentum_y_baru(nx, 
			std::vector<std::vector<double>>(ny,
		std::vector<double>(nz)));

		double dp_dy;
		double flux_x;
		double flux_y;
		double flux_z;
		double viscosity = 0.0;

		for (size_t i = 1; i < nx - 1; i++) {
			for (size_t j = 1; j < ny - 1; j++) {
				for (size_t k = 1; k < nz - 1; k++) {
				    double momentum_y_lama = rho[i][j][k] * v[i][j][k];
                
				    // Cara perhitungan nya sama saja kek momentum x //
				    // Yang membedeakan hanya lah di bagian momentum_y_lama //
				    // dan juga di akhir momentum_y_baru //
				    // dan juga dp_dy //
				        flux_x = (
					        rho[i+1][j][k] * u[i+1][j][k] * u[i+1][j][k] 
					        - rho[i-1][j][k] * u[i-1][j][k] * u[i-1][j][k]
				        ) / (2.0 * dx);

				        flux_y = (
					        rho[i][j+1][k] * v[i][j+1][k] * v[i][j+1][k] 
					        - rho[i][j-1][k] * v[i][j-1][k] * v[i][j-1][k]
				        ) / (2.0 * dy);

						flux_z = (
							rho[i][j][k+1] * v[i][j][k+1] * w[i][j][k+1]
							- rho[i][j][k-1] * v[i][j][k-1] * w[i][j][k-1]
						) / (2.0 * dz);

				        dp_dy = (p[i][j+1][k] - p[i][j-1][k]) / (2.0 * dy);

				        momentum_y_baru[i][j][k] = momentum_y_lama + dt * (
					        - flux_x - flux_y - flux_z - dp_dy + viscosity
				        );

				        momentum_y_baru[i][j][k] = momentum_y_baru[i][j][k] / rho[i][j][k];
				    }
			    }
		    }
		return momentum_y_baru;
	}

	// Kita akan membuat perhitungan momentum Z //
	std::vector<std::vector<std::vector<double>>> momentum_fluida_z (
		double dx,
		double dy,
		double dz,
		double dt,
		const std::vector<std::vector<std::vector<double>>> p
	) {
		// Buat random inisalisasi tapi ada batas nya //
		std::random_device rd;
		std::mt19937 gen(rd());
		std::uniform_real_distribution <> dis (0.0, 100.0);

		size_t nx = u.size();
		size_t ny = u[0].size();
		size_t nz = u[0][0].size();

		std::vector<std::vector<std::vector<double>>> momentum_z_baru (
            nx, std::vector<std::vector<double>> (ny, std::vector<double> (nz))
        );

		double flux_x;
		double flux_y;
		double flux_z;
		double dp_dz;
		double viscosity = 0.0;

		for (size_t i = 1; i < nx - 1; i++) {
			for (size_t j = 1; j < ny - 1; j++) {
				for (size_t k = 1; k < nz - 1; k++) {
                    
					// Sama kek sebelum nya cara perhitungan nya //
					// Cuma main mainin variabel saja sisa nya mekanisme perhitungan nya sama saja //
					double momentum_z_lama = rho[i][j][k] * w[i][j][k];

					flux_x = (
						rho[i+1][j][k] * u[i+1][j][k] * w[i+1][j][k]
						- rho[i-1][j][k] * u[i-1][j][k] * w[i-1][j][k]
					) / (2.0 * dx);

					flux_y = (
						rho[i][j+1][k] * v[i][j+1][k] * w[i][j+1][k]
						- rho[i][j-1][k] * v[i][j-1][k] * w[i][j-1][k]
					) / (2.0 * dy);

					flux_z = (
						rho[i][j][k+1] * u[i][j][k+1] * w[i][j][k+1]
						- rho[i][j][k-1] * u[i][j][k-1] * w[i][j][k-1]
					) / (2.0 * dz);
					
					dp_dz = (p[i][j][k+1] - p[i][j][k-1]) / (2.0 * dz);

					momentum_z_baru[i][j][k] = momentum_z_lama + dt * (
						- flux_x - flux_y - flux_z + viscosity
					);

					momentum_z_baru[i][j][k] = momentum_z_baru[i][j][k] / rho[i][j][k];
				}
			}
		}

		return momentum_z_baru;
	}
    
	// Biar kelihatan output nya dan muncul di terminal //
	// Kalau tanpa ini gak bisa muncul //
	void print_navier(std::vector<std::vector<std::vector<double>>>& v) {
		for (size_t i = 0; i < v.size(); i++) {
			for (size_t j = 0; j < v[i].size(); j++) {
				for (size_t k = 0; k < v[i][j].size(); k++) {
					std::cout << v[i][j][k] << " ";
				}
			}
		}
		std::cout << std::endl;
	}

	// Membuat free memory biar memori gak numpuk //
	// Tanpa ini bisa ngehang lzaptop gw //
	void bebas_memori(std::vector<std::vector<std::vector<double>>>& u,
	std::vector<std::vector<std::vector<double>>>& v,
    std::vector<std::vector<std::vector<double>>>& w) {
		u.clear();
		v.clear();
		w.clear();
	}
};

// Memulai program untuk eksekusi di c++ //
// Kalau tanpa ini si c++ gakk akan bisa eksekusi program yang kita ingin jalankan //
int main() {
	// Inisialisasi parameter dengan nilai yang tepat //
	double dx = 0.1;
	double dy = 0.1;
	double dz = 0.1;
	double dt = 0.01;
	
	// Ukuran grid yang kecil biar gak berat //
	size_t nx = 10;
	size_t ny = 10;
	size_t nz = 10;
	
	// Inisialisasi pressure field //
	std::vector<std::vector<std::vector<double>>> p(nx, 
		std::vector<std::vector<double>>(ny,
		std::vector<double>(nz, 1.0)));

	// Membuat inisalisasi biar gampang diimplementasikan //
	navier_stokes_3d_simulasi navier_stokes(dx, dy, dz, dt, p, nx, ny, nz);

	// Disini gw akan coba real time dulu //
	// dan pakai loop pasti cuma batas nya 100 saja //
	for (size_t i = 0; i < 100; i++) {
		std::cout << "=== Memulai Program Iterasi " << i + 1 << " ===" << std::endl;

		// Panggil perhitungan algortima yang sudah bikin //
		// Bagian x nya //
		std::vector<std::vector<std::vector<double>>> sim_x = navier_stokes.momentum_fluida_x(dx, dy, dz,dt, p);
		
		// Bagian y nya //
		std::vector<std::vector<std::vector<double>>> sim_y = navier_stokes.momentum_fluida_y(dx, dy, dz, dt, p);
		
		// Bagian z nya //
		std::vector<std::vector<std::vector<double>>> sim_z = navier_stokes.momentum_fluida_z(dx, dy, dz, dt, p);
	    
        // Langusng kita buat penampilan print nya //
		// Versi print x //
		std::cout << "sim_x = " << std::endl;
		navier_stokes.print_navier(sim_x);
        
		// Versi print y //
		std::cout << "sim_y = " << std::endl;
		navier_stokes.print_navier(sim_y);

		// Versi print z //
		std::cout << "sim_z = " << std::endl;
		navier_stokes.print_navier(sim_z);
        
		// Bersihin memori setelah 100 loop //
		std::cout << "=== Membersihkan memori ===" << std::endl;
		navier_stokes.bebas_memori(sim_x, sim_y, sim_z);
		std::cout << "=== Program selesai ===" << std::endl;
	}

	// Akhiri program nya //
	return 0;
}